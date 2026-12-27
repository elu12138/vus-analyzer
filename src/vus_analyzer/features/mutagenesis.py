"""Local mutant construction and restrained OpenMM energy minimization.

The mutant model is built from atom templates with PDBFixer/OpenMM, then
validated by reloading the written coordinates.  A failed build never falls
back to the wild-type coordinates (which would silently report fake mutant
features).
"""

from __future__ import annotations

import math
import random
import re
import uuid
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np
from Bio.PDB import MMCIFParser, PDBIO, PDBParser

from vus_analyzer.config import RelaxationThresholds, load_thresholds
from vus_analyzer.errors import MutagenesisError, OptionalDependencyError
from vus_analyzer.schemas import AA1_TO_3, MappedStructure, MutationQuery

AA3_BY_ONE = {v: k for k, v in AA1_TO_3.items()}


@dataclass
class MutantModel:
    wt_prepared_path: Path
    mutant_path: Path
    mutation_applied: bool
    relaxed: bool
    method: str
    geometry_quality: str
    warnings: list[str] = field(default_factory=list)
    relax_stats: dict[str, Any] = field(default_factory=dict)
    template_path: Path | None = None


def _require_openmm() -> tuple[Any, Any, Any, Any]:
    try:
        import openmm as mm
        import openmm.app as app
        import openmm.unit as unit
        from pdbfixer import PDBFixer
    except Exception as exc:  # pragma: no cover - depends on optional install
        raise OptionalDependencyError(
            "突变建模需要 OpenMM + PDBFixer（本仓库已随包提供 PDBFixer 源码）。"
            "请执行: pip install 'openmm>=8.4' 后重新运行；纯静态模式当前也需要该依赖，"
            "以免用野生型坐标冒充突变体。原始错误: " + str(exc)
        ) from exc
    return mm, app, unit, PDBFixer


def mmcif_or_pdb_to_pdb(input_path: Path | str, out_pdb: Path | str) -> Path:
    """Write a clean single-model PDB for PDBFixer from mmCIF or PDB input."""
    input_path, out_pdb = Path(input_path), Path(out_pdb)
    out_pdb.parent.mkdir(parents=True, exist_ok=True)
    suffix = input_path.suffix.lower()
    try:
        if suffix == ".cif":
            structure = MMCIFParser(QUIET=True, auth_chains=True).get_structure(
                "vus", str(input_path)
            )
        elif suffix in {".pdb", ".ent"}:
            structure = PDBParser(QUIET=True).get_structure("vus", str(input_path))
        else:
            raise MutagenesisError(f"不支持的坐标格式: {input_path.suffix}")
    except MutagenesisError:
        raise
    except Exception as exc:
        raise MutagenesisError(f"读取结构失败 {input_path.name}: {exc}") from exc
    # PDBIO by default writes the first model only and preserves chain/residue ids.
    io = PDBIO()
    io.set_structure(structure)
    try:
        io.save(str(out_pdb))
    except Exception as exc:
        raise MutagenesisError(f"写入 PDB 失败 {out_pdb}: {exc}") from exc
    if not out_pdb.is_file() or out_pdb.stat().st_size < 100:
        raise MutagenesisError(f"PDB 转换输出为空: {out_pdb}")
    return out_pdb


def _residue_in_fixer(fixer: Any, chain_id: str, res_seq: int) -> Any | None:
    for chain in fixer.topology.chains():
        if chain.id != chain_id:
            continue
        for res in chain.residues():
            try:
                if int(res.id) == int(res_seq):
                    return res
            except (TypeError, ValueError):
                continue
    return None


def _write_fixer_pdb(app: Any, fixer: Any, out_pdb: Path) -> None:
    out_pdb.parent.mkdir(parents=True, exist_ok=True)
    with out_pdb.open("w", encoding="utf-8") as handle:
        app.PDBFile.writeFile(fixer.topology, fixer.positions, handle, keepIds=True)


def _seed_for_build() -> None:
    """OpenMM's addHydrogens uses Python/numpy randomness for initial H placement.

    Without this, two runs of the same variant can choose different hydrogen
    rotamers / histidine tautomers and produce different H-bond counts.  Seeding
    makes the geometry stage reproducible.  This does not make hydrogen
    placement experimentally determined; it is still a pH-rule model.
    """
    random.seed(42)
    np.random.seed(42)


def _safe_file_tag(value: str, limit: int = 36) -> str:
    cleaned = re.sub(r"[^A-Za-z0-9._-]+", "_", value).strip("._-")
    return (cleaned or "model")[:limit]


def _validate_written_residue(
    path: Path, chain_id: str, res_seq: int, expected_resname: str
) -> None:
    try:
        structure = PDBParser(QUIET=True).get_structure("check", str(path))
        chain = next(structure.get_models())[chain_id]
        target = next(
            r
            for r in chain
            if r.id[0] == " " and int(r.id[1]) == int(res_seq)
        )
    except Exception as exc:
        raise MutagenesisError(f"无法重新读取构建结果 {path.name}: {exc}") from exc
    observed = target.get_resname().strip().upper()
    if observed != expected_resname.upper():
        raise MutagenesisError(
            f"突变体校验失败：期望 {chain_id}:{res_seq} 为 {expected_resname}，实际为 {observed}"
        )


def prepare_wild_type(
    input_path: Path | str, out_pdb: Path | str, *, ph: float = 7.4
) -> Path:
    """Convert a structure to PDB, add missing heavy atoms/hydrogens, keep sequence."""
    mm, app, unit, PDBFixer = _require_openmm()
    del unit
    out_pdb = Path(out_pdb)
    # Short, unique raw name avoids exceeding Windows legacy path limits on long work dirs.
    raw_pdb = out_pdb.parent / f".raw-{uuid.uuid4().hex[:8]}.pdb"
    mmcif_or_pdb_to_pdb(input_path, raw_pdb)
    try:
        # Use the single-threaded Reference platform for deterministic H placement/minimization.
        reference = mm.Platform.getPlatformByName("Reference")
        fixer = PDBFixer(filename=str(raw_pdb), platform=reference)
        # Never invent missing residues/loops; mapping already guarantees target coverage.
        fixer.findMissingResidues()
        fixer.missingResidues = {}
        fixer.findMissingAtoms()
        _seed_for_build()
        fixer.addMissingAtoms(seed=42)
        _seed_for_build()
        fixer.addMissingHydrogens(ph)
        _write_fixer_pdb(app, fixer, out_pdb)
    except MutagenesisError:
        raise
    except Exception as exc:
        raise MutagenesisError(f"野生型结构加氢/补重原子失败: {exc}") from exc
    finally:
        raw_pdb.unlink(missing_ok=True)
    return out_pdb


def build_mutant_template(
    wt_pdb_path: Path | str,
    *,
    chain_id: str,
    res_seq: int,
    wt_aa: str,
    mut_aa: str,
    out_pdb: Path | str,
    ph: float = 7.4,
) -> Path:
    """Apply one point mutation with PDBFixer templates and add hydrogens/templates."""
    mm, app, unit, PDBFixer = _require_openmm()
    del unit
    out_pdb = Path(out_pdb)
    old_name = AA1_TO_3[wt_aa].upper()
    new_name = AA1_TO_3[mut_aa].upper()
    try:
        reference = mm.Platform.getPlatformByName("Reference")
        fixer = PDBFixer(filename=str(wt_pdb_path), platform=reference)
        target = _residue_in_fixer(fixer, chain_id, res_seq)
        if target is None:
            raise MutagenesisError(f"PDBFixer 找不到链 {chain_id}:{res_seq}")
        if target.name != old_name:
            raise MutagenesisError(
                f"突变前校验失败：链 {chain_id}:{res_seq} 是 {target.name}，不是 {old_name}"
            )
        fixer.applyMutations([f"{old_name}-{int(res_seq)}-{new_name}"], chain_id)
        # Do not allow PDBFixer to fill long unresolved loops; this would be a different model.
        fixer.findMissingResidues()
        fixer.missingResidues = {}
        fixer.findMissingAtoms()
        _seed_for_build()
        fixer.addMissingAtoms(seed=42)
        _seed_for_build()
        fixer.addMissingHydrogens(ph)
        _write_fixer_pdb(app, fixer, out_pdb)
    except MutagenesisError:
        raise
    except Exception as exc:
        raise MutagenesisError(
            f"构建 {wt_aa}{res_seq}{mut_aa} 突变体失败（PDBFixer/OpenMM）：{exc}"
        ) from exc
    _validate_written_residue(out_pdb, chain_id, res_seq, new_name)
    return out_pdb


def local_relax(
    input_pdb: Path | str,
    *,
    chain_id: str,
    res_seq: int,
    out_pdb: Path | str,
    settings: RelaxationThresholds | None = None,
) -> dict[str, Any]:
    """Restrained local minimization with OpenMM/AMBER14 implicit solvent.

    All heavy atoms outside ``radius_angstrom`` of the target CA, plus every
    backbone heavy atom at any distance, are restrained to their starting
    positions.  Side-chain heavy atoms inside the shell (and hydrogen atoms)
    are free to relax.  The energy is implicit-solvent OBC2 (not explicit-solvent
    MD and not a folding free-energy calculation).
    """
    mm, app, unit, _PDBFixer = _require_openmm()
    cfg = settings or load_thresholds().relaxation
    input_pdb, out_pdb = Path(input_pdb), Path(out_pdb)
    try:
        pdb = app.PDBFile(str(input_pdb))
        forcefield = app.ForceField("amber14-all.xml", "implicit/obc2.xml")
        system = forcefield.createSystem(
            pdb.topology,
            nonbondedMethod=app.CutoffNonPeriodic,
            nonbondedCutoff=float(cfg.nonbonded_cutoff_nm) * unit.nanometer,
            constraints=None,
        )
        target_ca = None
        for atom in pdb.topology.atoms():
            if atom.residue.chain.id == chain_id and str(atom.residue.id) == str(res_seq) and atom.name == "CA":
                target_ca = pdb.positions[atom.index]
                break
        if target_ca is None:
            raise MutagenesisError(f"OpenMM 坐标中找不到目标 CA：{chain_id}:{res_seq}")

        backbone = {"N", "CA", "C", "O", "OXT"}
        movable_heavy: set[int] = set()
        all_hydrogen: set[int] = set()
        for atom in pdb.topology.atoms():
            element = atom.element.symbol.upper() if atom.element is not None else atom.name[0].upper()
            pos = pdb.positions[atom.index]
            dist_nm = math.dist(
                [pos[0].value_in_unit(unit.nanometer), pos[1].value_in_unit(unit.nanometer), pos[2].value_in_unit(unit.nanometer)],
                [target_ca[0].value_in_unit(unit.nanometer), target_ca[1].value_in_unit(unit.nanometer), target_ca[2].value_in_unit(unit.nanometer)],
            )
            if element == "H":
                all_hydrogen.add(atom.index)
            elif atom.name not in backbone and dist_nm * 10.0 < float(cfg.radius_angstrom):
                movable_heavy.add(atom.index)
        movable = movable_heavy | all_hydrogen

        restraint = mm.CustomExternalForce("k*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
        restraint.addGlobalParameter("k", float(cfg.restraint_k_kj_mol_nm2))
        for name in ("x0", "y0", "z0"):
            restraint.addPerParticleParameter(name)
        for atom in pdb.topology.atoms():
            if atom.index in movable:
                continue
            pos = pdb.positions[atom.index]
            restraint.addParticle(
                atom.index,
                [float(pos[i].value_in_unit(unit.nanometer)) for i in range(3)],
            )
        system.addForce(restraint)
        integrator = mm.LangevinMiddleIntegrator(
            300.0 * unit.kelvin, 1.0 / unit.picosecond, 0.002 * unit.picosecond
        )
        platform = mm.Platform.getPlatformByName("CPU")
        # One CPU thread avoids floating-point reduction-order variation across runs.
        # We measured that even DeterministicForces=True still gave tiny energy drift
        # between repeated runs in this environment, so we choose the reproducible
        # single-thread path for this local minimization.
        simulation = app.Simulation(
            pdb.topology, system, integrator, platform, {"Threads": "1"}
        )
        simulation.context.setPositions(pdb.positions)
        initial_energy = simulation.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(
            unit.kilojoule_per_mole
        )
        mm.LocalEnergyMinimizer.minimize(
            simulation.context,
            10.0 * unit.kilojoule_per_mole / unit.nanometer,
            int(cfg.max_iterations),
        )
        state = simulation.context.getState(getPositions=True, getEnergy=True)
        final_energy = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        if not (math.isfinite(float(initial_energy)) and math.isfinite(float(final_energy))):
            raise MutagenesisError("能量最小化产生了非有限能量")
        if final_energy > initial_energy + 1.0:
            raise MutagenesisError(
                f"能量最小化未降低势能（{initial_energy:.1f} → {final_energy:.1f} kJ/mol）"
            )
        final_positions = state.getPositions()
        fixed_indices = [i for i in range(pdb.topology.getNumAtoms()) if i not in movable]

        def displacement_angstrom(index: int) -> float:
            p0 = pdb.positions[index].value_in_unit(unit.angstrom)
            p1 = final_positions[index].value_in_unit(unit.angstrom)
            return math.dist([float(x) for x in p0], [float(x) for x in p1])

        fixed_disp = [displacement_angstrom(i) for i in fixed_indices]
        movable_disp = [displacement_angstrom(i) for i in movable_heavy]
        max_fixed = max(fixed_disp, default=0.0)
        if max_fixed > 0.25:
            raise MutagenesisError(
                f"局部最小化破坏了固定约束：固定重原子最大位移 {max_fixed:.3f} Å"
            )
        out_pdb.parent.mkdir(parents=True, exist_ok=True)
        with out_pdb.open("w", encoding="utf-8") as handle:
            app.PDBFile.writeFile(pdb.topology, final_positions, handle, keepIds=True)
        return {
            "initial_energy_kj_mol": round(float(initial_energy), 3),
            "final_energy_kj_mol": round(float(final_energy), 3),
            "max_iterations": int(cfg.max_iterations),
            "radius_angstrom": float(cfg.radius_angstrom),
            "restraint_k_kj_mol_nm2": float(cfg.restraint_k_kj_mol_nm2),
            "movable_heavy_atoms": len(movable_heavy),
            "movable_total_atoms": len(movable),
            "max_fixed_heavy_displacement_angstrom": round(float(max_fixed), 4),
            "max_movable_heavy_displacement_angstrom": round(float(max(movable_disp, default=0.0)), 4),
            "forcefield": "amber14-all.xml + implicit/obc2.xml",
            "energy_minimizer": "OpenMM.LocalEnergyMinimizer",
            "simulation_context": "NoPeriodic / OBC2 implicit solvent, CPU (Threads=1 for reproducibility)",
        }
    except MutagenesisError:
        raise
    except Exception as exc:
        raise MutagenesisError(f"OpenMM 局部最小化失败: {exc}") from exc


class SidechainMutator:
    """High-level builder used by the pipeline: WT preparation + mutant + relax."""

    def __init__(self, settings: RelaxationThresholds | None = None) -> None:
        self.settings = settings or load_thresholds().relaxation

    def build(
        self,
        mapped: MappedStructure,
        query: MutationQuery,
        out_dir: Path | str,
        *,
        relax: bool,
    ) -> MutantModel:
        if mapped.mapped_insertion_code:
            raise MutagenesisError(
                "当前突变构建器要求结构残基无插入码；"
                f"目标为 {mapped.chain_id}:{mapped.mapped_res_seq}{mapped.mapped_insertion_code}。"
                "请使用无插入码的 AlphaFold 模型，或先进行人工结构准备。"
            )
        out_dir = Path(out_dir)
        out_dir.mkdir(parents=True, exist_ok=True)
        source_short = "AF" if mapped.source == "AlphaFoldDB" else mapped.source
        version_tag = _safe_file_tag(mapped.structure_version or "v")
        tag = f"{query.tag}_{source_short}_{version_tag}"
        wt_prepared = out_dir / f"{tag}_wt_prepared.pdb"
        template = out_dir / f"{tag}_mutant_template.pdb"
        relaxed = out_dir / f"{tag}_mutant_relaxed.pdb"
        prepare_wild_type(mapped.structure_path, wt_prepared)
        build_mutant_template(
            wt_prepared,
            chain_id=mapped.chain_id,
            res_seq=mapped.mapped_res_seq,
            wt_aa=query.wt_aa,
            mut_aa=query.mut_aa,
            out_pdb=template,
        )
        stats: dict[str, Any] = {}
        warnings: list[str] = []
        if relax:
            stats = local_relax(
                template,
                chain_id=mapped.chain_id,
                res_seq=mapped.mapped_res_seq,
                out_pdb=relaxed,
                settings=self.settings,
            )
            return MutantModel(
                wt_prepared_path=wt_prepared,
                mutant_path=relaxed,
                template_path=template,
                mutation_applied=True,
                relaxed=True,
                method="PDBFixer template mutation + hydrogen placement + restrained OpenMM local minimization",
                geometry_quality="relaxed_local",
                warnings=warnings,
                relax_stats=stats,
            )
        warnings.append(
            "快速模式未做能量最小化：突变侧链来自原子模板刚体坐标，位阻/氢键可能含建模伪影；"
            "该结果不用于校准概率输出。"
        )
        return MutantModel(
            wt_prepared_path=wt_prepared,
            mutant_path=template,
            template_path=None,
            mutation_applied=True,
            relaxed=False,
            method="PDBFixer template mutation + hydrogen placement (no energy minimization)",
            geometry_quality="unrelaxed_template",
            warnings=warnings,
            relax_stats={},
        )
