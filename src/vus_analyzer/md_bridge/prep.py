"""Optional Tier 2 short explicit-solvent MD runner and local-relaxation facade.

This module is deliberately imported only from ``MDMode.AUTO/FULL`` paths.  A
real explicit-solvent run can take minutes to hours; the default CLI mode is
``relax`` and does not execute MD.
"""

from __future__ import annotations

import json
import math
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from vus_analyzer.config import MDThresholds, ThresholdConfig, load_thresholds
from vus_analyzer.errors import OptionalDependencyError, VusAnalyzerError
from vus_analyzer.features.mutagenesis import (
    build_mutant_template,
    local_relax,
    mmcif_or_pdb_to_pdb,
    prepare_wild_type,
)
from vus_analyzer.mapping.aligner import StructureMapper
from vus_analyzer.schemas import (
    DynamicFeatureReport,
    MappedStructure,
    MutationQuery,
    StaticFeatureReport,
)


def _require_openmm() -> tuple[Any, Any, Any]:
    try:
        import openmm as mm
        import openmm.app as app
        import openmm.unit as unit
    except Exception as exc:  # pragma: no cover - optional dependency
        raise OptionalDependencyError(
            "Tier 2 MD 需要 OpenMM。请执行: pip install 'openmm>=8.4' 'mdtraj>=1.9'。"
            + str(exc)
        ) from exc
    return mm, app, unit


@dataclass
class MDConfig:
    prod_ns: float = 5.0
    settings: MDThresholds | None = None

    def resolved(self) -> MDThresholds:
        return self.settings or MDThresholds(prod_ns=self.prod_ns)


class OpenMMBridge:
    """Composition facade for local relaxation and short explicit-solvent MD."""

    def __init__(self, config: MDConfig | None = None) -> None:
        self.config = config or MDConfig()

    def run_local_relaxation(
        self,
        input_path: Path | str,
        *,
        chain_id: str,
        res_seq: int,
        out_pdb: Path | str,
        wt_aa: str,
        mut_aa: str,
    ) -> Path:
        """Build a mutant template then locally minimize it (reference-compatible API)."""
        out_pdb = Path(out_pdb)
        wt_pdb = out_pdb.with_suffix(".wt_prepared.pdb")
        template = out_pdb.with_suffix(".template.pdb")
        prepare_wild_type(input_path, wt_pdb)
        build_mutant_template(
            wt_pdb, chain_id=chain_id, res_seq=res_seq, wt_aa=wt_aa, mut_aa=mut_aa,
            out_pdb=template,
        )
        local_relax(
            template, chain_id=chain_id, res_seq=res_seq, out_pdb=out_pdb,
            settings=(load_thresholds().relaxation),
        )
        return out_pdb


def _platform_properties(settings: MDThresholds) -> tuple[Any, dict[str, str]]:
    mm, _app, _unit = _require_openmm()
    cpu = mm.Platform.getPlatformByName("CPU")
    # MD is exploratory and throughput matters more than bitwise reproducibility.
    return cpu, {"Threads": str(max(1, min(int(settings.threads), 32)))}


def _solvate_and_build(
    pdb_path: Path, settings: MDThresholds
) -> tuple[Any, Any, list[Any], Any, Any, Any]:
    mm, app, unit = _require_openmm()
    pdb = app.PDBFile(str(pdb_path))
    forcefield = app.ForceField("amber14-all.xml", "amber14/tip3p.xml")
    modeller = app.Modeller(pdb.topology, pdb.positions)
    modeller.addSolvent(
        forcefield,
        model="tip3p",
        padding=float(settings.solvent_padding_nm) * unit.nanometer,
        ionicStrength=float(settings.ionic_strength_molar) * unit.molar,
        neutralize=True,
        boxShape="dodecahedron",
    )
    topology, positions = modeller.topology, modeller.positions
    system = forcefield.createSystem(
        topology,
        nonbondedMethod=app.PME,
        nonbondedCutoff=1.0 * unit.nanometer,
        constraints=app.HBonds,
        rigidWater=True,
    )
    barostat = mm.MonteCarloBarostat(1.0 * unit.bar, float(settings.temperature_k) * unit.kelvin, 25)
    barostat.setFrequency(0)  # NVT first; enabled after NVT equilibration.
    system.addForce(barostat)
    return topology, positions, forcefield, system, barostat, (mm, app, unit)


def _run_one(
    pdb_path: Path,
    run_dir: Path,
    tag: str,
    settings: MDThresholds,
    prod_ns: float,
) -> dict[str, Any]:
    mm, app, unit = _require_openmm()
    run_dir.mkdir(parents=True, exist_ok=True)
    topology, positions, _forcefield, system, barostat, _ = _solvate_and_build(pdb_path, settings)
    solvated_pdb = run_dir / f"{tag}_solvated.pdb"
    with solvated_pdb.open("w", encoding="utf-8") as handle:
        app.PDBFile.writeFile(topology, positions, handle, keepIds=True)
    integrator = mm.LangevinMiddleIntegrator(
        float(settings.temperature_k) * unit.kelvin,
        float(settings.friction_per_ps) / unit.picosecond,
        float(settings.timestep_fs) * unit.femtosecond,
    )
    integrator.setRandomNumberSeed(int(settings.random_seed))
    platform, platform_properties = _platform_properties(settings)
    simulation = app.Simulation(topology, system, integrator, platform, platform_properties)
    simulation.context.setPositions(positions)
    simulation.minimizeEnergy(
        tolerance=10.0 * unit.kilojoule_per_mole / unit.nanometer,
        maxIterations=int(settings.minimize_iterations),
    )
    simulation.context.setVelocitiesToTemperature(
        float(settings.temperature_k) * unit.kelvin, int(settings.random_seed)
    )
    timestep_fs = float(settings.timestep_fs)
    nvt_steps = max(1, int(round(float(settings.nvt_ps) * 1000.0 / timestep_fs)))
    npt_steps = max(1, int(round(float(settings.npt_ps) * 1000.0 / timestep_fs)))
    prod_steps = max(1, int(round(float(prod_ns) * 1_000_000.0 / timestep_fs)))
    start = time.perf_counter()
    simulation.step(nvt_steps)
    # Enable the barostat for NPT equilibration and production.
    barostat.setFrequency(25)
    simulation.context.reinitialize(preserveState=True)
    simulation.step(npt_steps)
    dcd_path = run_dir / f"{tag}_prod.dcd"
    log_path = run_dir / f"{tag}_prod.csv"
    report_interval = max(1, prod_steps // max(1, int(settings.trajectory_frames)))
    simulation.reporters.append(app.DCDReporter(str(dcd_path), report_interval, append=False))
    simulation.reporters.append(
        app.StateDataReporter(
            str(log_path), report_interval, step=True, potentialEnergy=True,
            temperature=True, speed=True, separator=",",
        )
    )
    simulation.step(prod_steps)
    elapsed = round(time.perf_counter() - start, 3)
    return {
        "tag": tag,
        "topology_pdb": str(solvated_pdb),
        "dcd": str(dcd_path),
        "log_csv": str(log_path),
        "steps": {"nvt": nvt_steps, "npt": npt_steps, "production": prod_steps},
        "production_ns": prod_ns,
        "report_interval": report_interval,
        "elapsed_seconds": elapsed,
        "solvated_atoms": int(topology.getNumAtoms()),
    }


def run_tier2_md(
    *,
    query: MutationQuery,
    mapped: MappedStructure,
    features: StaticFeatureReport,
    md_dir: Path | str,
    prod_ns: float = 5.0,
    thresholds: ThresholdConfig | None = None,
) -> DynamicFeatureReport:
    """Run one WT and one mutant short explicit-solvent trajectory, then analyze.

    This is a single-replicate exploratory simulation.  It is intentionally not
    the default CLI path because a meaningful 5 ns run on CPU is expensive.
    """
    cfg = thresholds or load_thresholds()
    settings = cfg.md.model_copy(update={"prod_ns": float(prod_ns)})
    _mm, _app, _unit = _require_openmm()
    try:
        import mdtraj  # noqa: F401
    except Exception as exc:
        raise OptionalDependencyError(
            "Tier 2 MD 轨迹分析需要 mdtraj。请执行: pip install 'mdtraj>=1.9'。"
            + str(exc)
        ) from exc
    if features.wt_prepared_path is None or not Path(features.wt_prepared_path).is_file():
        raise VusAnalyzerError("Tier 2 MD 缺少加氢后的 WT 结构")
    if features.mutant_structure_path is None or not Path(features.mutant_structure_path).is_file():
        raise VusAnalyzerError("Tier 2 MD 缺少突变体结构")
    md_dir = Path(md_dir)
    md_dir.mkdir(parents=True, exist_ok=True)
    started = time.perf_counter()
    wt_run = _run_one(Path(features.wt_prepared_path), md_dir, "wt", settings, float(prod_ns))
    mut_run = _run_one(Path(features.mutant_structure_path), md_dir, "mut", settings, float(prod_ns))
    from vus_analyzer.md_bridge.analyzer import TrajectoryAnalyzer

    report = TrajectoryAnalyzer().compare_wt_mut(
        wt_top=wt_run["topology_pdb"],
        wt_dcd=wt_run["dcd"],
        mut_top=mut_run["topology_pdb"],
        mut_dcd=mut_run["dcd"],
        res_seq=mapped.mapped_res_seq,
        simulation_ns=float(prod_ns),
        clash_resolved_after_relax=(features.clash_count == 0),
    )
    report.replicates = 1
    report.notes.extend(
        [
            f"协议：NVT {settings.nvt_ps} ps + NPT {settings.npt_ps} ps + 生产 {prod_ns} ns；"
            f"最小化最多 {settings.minimize_iterations} 步，300 K，0.15 M NaCl，TIP3P，AMBER14。",
            "未做多次独立重复；热力学与动力学结论均需更长采样和重复实验验证。",
        ]
    )
    report.raw_metrics["protocol"] = {
        "wt": wt_run,
        "mut": mut_run,
        "wall_seconds": round(time.perf_counter() - started, 3),
        "thresholds": settings.model_dump(),
    }
    (md_dir / "md_summary.json").write_text(
        json.dumps(report.model_dump(mode="json"), ensure_ascii=False, indent=2), encoding="utf-8"
    )
    return report
