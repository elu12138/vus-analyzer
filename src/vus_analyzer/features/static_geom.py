"""Static geometry features on explicitly built WT and mutant structures."""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

import numpy as np
from Bio.PDB.SASA import ShrakeRupley
from scipy.spatial import cKDTree

from vus_analyzer import __version__
from vus_analyzer.config import GeometryThresholds, load_thresholds
from vus_analyzer.errors import MappingError, MutagenesisError
from vus_analyzer.mapping.aligner import StructureMapper
from vus_analyzer.schemas import (
    AA1_TO_3,
    AA3_TO_1,
    ClashDetail,
    MappedStructure,
    MutationQuery,
    StaticFeatureReport,
)

# Bondi (1964) van der Waals radii in Å.  Hydrogen is excluded from clash counts.
VDW_RADII = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80, "SE": 1.90, "H": 1.20}
BACKBONE_ATOMS = {"N", "CA", "C", "O", "OXT"}
POLAR_ELEMENTS = {"N", "O", "S"}
STANDARD_RESNAMES = set(AA3_TO_1) | {"MSE"}
# Tien et al. (2013) theoretical maximum solvent-accessible surface area (Å²).
MAX_ASA = {
    "ALA": 129.0, "ARG": 274.0, "ASN": 195.0, "ASP": 193.0, "CYS": 167.0,
    "GLN": 225.0, "GLU": 223.0, "GLY": 75.0, "HIS": 224.0, "ILE": 197.0,
    "LEU": 201.0, "LYS": 236.0, "MET": 224.0, "PHE": 240.0, "PRO": 159.0,
    "SER": 130.0, "THR": 172.0, "TRP": 285.0, "TYR": 263.0, "VAL": 174.0,
}
SALT_BRIDGE_CUTOFF = 4.0
POSITIVE_ATOMS = {"ARG": {"NE", "NH1", "NH2"}, "LYS": {"NZ"}}
NEGATIVE_ATOMS = {"ASP": {"OD1", "OD2"}, "GLU": {"OE1", "OE2"}}


def _element(atom: Any) -> str:
    element = getattr(atom, "element", None)
    if element:
        return str(element).strip().upper()
    name = atom.get_name().strip()
    return "H" if name.startswith("H") or (name[:1].isdigit() and "H" in name) else name[0].upper()


def _resname(residue: Any) -> str:
    return residue.get_resname().strip().upper()


def _res_is_standard(residue: Any) -> bool:
    return residue.id[0] == " " and _resname(residue) in STANDARD_RESNAMES


def _normalize_resname(resname: str) -> str:
    return {"MSE": "MET"}.get(resname.upper(), resname.upper())


def _find_target(chain: Any, mapped: MappedStructure) -> Any:
    for residue in chain:
        if (
            residue.id[0] == " "
            and int(residue.id[1]) == int(mapped.mapped_res_seq)
            and str(residue.id[2]).strip() == str(mapped.mapped_insertion_code or "").strip()
        ):
            return residue
    raise MappingError(
        f"在链 {mapped.chain_id} 中找不到目标残基 "
        f"{mapped.mapped_res_seq}{mapped.mapped_insertion_code or ''}"
    )


def _heavy_atoms(residue: Any) -> list[Any]:
    return [atom for atom in residue.get_atoms() if _element(atom) not in {"H", "D"}]


def _distance(a: Any, b: Any) -> float:
    return float(np.linalg.norm(np.asarray(a.coord, dtype=float) - np.asarray(b.coord, dtype=float)))


def _is_covalent_pair(
    target_res: Any,
    target_idx: int,
    target_atom: Any,
    other_res: Any,
    other_idx: int,
    other_atom: Any,
    distance: float,
) -> bool:
    """Exclude covalent peptide/disulfide bonds from non-bonded clash counts."""
    if (
        abs(other_idx - target_idx) == 1
        and target_atom.get_name() in BACKBONE_ATOMS
        and other_atom.get_name() in BACKBONE_ATOMS
    ):
        # Peptide-bond C-N is 1-2 and CA-N / C-CA / C=O...N are 1-3 neighbours
        # across the peptide plane.  Their distances are legitimately below the
        # sum of van der Waals radii and must not be reported as steric clashes.
        return True
    if (
        _normalize_resname(_resname(target_res)) == "CYS"
        and _normalize_resname(_resname(other_res)) == "CYS"
        and target_atom.get_name() == "SG"
        and other_atom.get_name() == "SG"
        and distance < 2.50
    ):
        return True
    return False


class StaticFeatureExtractor:
    """Compute pLDDT/PAE, RSA, steric clashes, H-bonds and salt bridges.

    ``extract`` requires a real mutant coordinate file.  It deliberately has no
    fallback to the wild-type structure: silently using WT coordinates for
    "mutant features" is the most dangerous failure mode in this workflow.
    """

    def __init__(self, settings: GeometryThresholds | None = None) -> None:
        self.cfg = settings or load_thresholds().geometry

    def _extract_plddt(self, chain: Any, target_res: Any) -> tuple[float | None, float | None]:
        ca_target = target_res["CA"] if "CA" in target_res else None
        if ca_target is None:
            raise MappingError(f"目标残基 {target_res.id[1]} 缺少 CA 原子，无法读取 pLDDT")
        ca_atoms = [res["CA"] for res in chain if _res_is_standard(res) and "CA" in res]
        coords = np.asarray([atom.coord for atom in ca_atoms], dtype=float)
        distances = np.linalg.norm(coords - np.asarray(ca_target.coord, dtype=float), axis=1)
        mask = distances <= float(self.cfg.neighbor_radius_angstrom)
        target_plddt = float(ca_target.get_bfactor())
        local_mean = float(np.mean([float(ca_atoms[i].get_bfactor()) for i in np.flatnonzero(mask)])) if mask.any() else target_plddt
        return round(target_plddt, 2), round(local_mean, 2)

    def _calc_rsa(self, raw_structure: Any, mapped: MappedStructure, target_res: Any) -> float:
        try:
            # Shrake-Rupley on heavy atoms only; B-factors do not affect SASA.
            calculator = ShrakeRupley(probe_radius=1.4, n_points=100)
            model = next(raw_structure.get_models())
            calculator.compute(model, level="R")
            sasa = float(target_res.sasa)
            max_asa = MAX_ASA.get(_normalize_resname(_resname(target_res)))
            if max_asa is None or not math.isfinite(sasa):
                raise MappingError("目标残基类型没有可用的最大 ASA 参考值")
            return round(min(1.0, max(0.0, sasa / max_asa)), 4)
        except MappingError:
            raise
        except Exception as exc:
            raise MappingError(f"Shrake-Rupley RSA 计算失败: {exc}") from exc

    def _steric_env(
        self, chain: Any, target_res: Any, *, collect_details: bool
    ) -> tuple[int, float, list[ClashDetail]]:
        chain_residues = list(chain)
        try:
            target_idx = chain_residues.index(target_res)
        except ValueError as exc:
            raise MappingError("目标残基不属于给定链") from exc
        other_atoms: list[Any] = []
        other_indices: list[int] = []
        for idx, residue in enumerate(chain_residues):
            if residue is target_res or not _res_is_standard(residue):
                continue
            for atom in _heavy_atoms(residue):
                other_atoms.append(atom)
                other_indices.append(idx)
        if not other_atoms:
            return 0, 0.0, []
        coords = np.asarray([atom.coord for atom in other_atoms], dtype=float)
        tree = cKDTree(coords)
        tolerance = float(self.cfg.clash_tolerance_angstrom)
        count = 0
        max_overlap = 0.0
        details: list[ClashDetail] = []
        target_atoms = _heavy_atoms(target_res)
        for atom in target_atoms:
            element = _element(atom)
            r_i = VDW_RADII.get(element, 1.70)
            candidates = tree.query_ball_point(np.asarray(atom.coord, dtype=float), r_i + 1.9 + tolerance)
            for pos in candidates:
                other = other_atoms[pos]
                other_res = other.get_parent()
                distance = _distance(atom, other)
                if _is_covalent_pair(
                    target_res, target_idx, atom, other_res, other_indices[pos], other, distance
                ):
                    continue
                r_j = VDW_RADII.get(_element(other), 1.70)
                overlap = r_i + r_j - distance
                if overlap >= tolerance:
                    count += 1
                    max_overlap = max(max_overlap, overlap)
                    if collect_details:
                        details.append(
                            ClashDetail(
                                target_atom=atom.get_name().strip(),
                                target_res_name=_resname(target_res),
                                neighbor_res_seq=int(other_res.id[1]),
                                neighbor_res_name=_resname(other_res),
                                neighbor_chain=str(other_res.get_parent().id),
                                neighbor_atom=other.get_name().strip(),
                                distance=round(distance, 3),
                                overlap=round(overlap, 3),
                                coord_target=[round(float(v), 3) for v in atom.coord],
                                coord_neighbor=[round(float(v), 3) for v in other.coord],
                            )
                        )
        details.sort(key=lambda d: (-d.overlap, d.neighbor_res_seq, d.neighbor_atom))
        return count, round(max_overlap, 3), details[:100]

    @staticmethod
    def _polar_pair_label(
        target_res: Any, target_atom: str, other_res: Any, other_atom: str
    ) -> str:
        return (
            f"{_resname(target_res)}{int(target_res.id[1])}:{target_atom} — "
            f"{_resname(other_res)}{int(other_res.id[1])}:{other_atom}"
        )

    def _hbond_pairs(self, chain: Any, target_res: Any) -> tuple[dict[tuple[Any, ...], tuple[float, str]], bool]:
        """Return target-involving H-bonds (or polar contacts if no H present)."""
        residues = [r for r in chain if _res_is_standard(r)]
        all_atoms = [a for r in residues for a in r.get_atoms()]
        has_hydrogens = any(_element(a) == "H" for a in all_atoms)
        target_atoms = list(target_res.get_atoms())
        max_dist = float(self.cfg.hbond_distance_max_angstrom)
        min_angle = float(self.cfg.hbond_angle_min_deg)
        pairs: dict[tuple[Any, ...], tuple[float, str]] = {}
        if not has_hydrogens:
            # Explicitly a proxy, never presented as a geometric H-bond count.
            for atom in target_atoms:
                if _element(atom) not in POLAR_ELEMENTS:
                    continue
                for other_res in residues:
                    if other_res is target_res:
                        continue
                    others = [
                        a for a in other_res.get_atoms()
                        if _element(a) in POLAR_ELEMENTS and _element(a) != "H"
                    ]
                    if not others:
                        continue
                    coords = np.asarray([a.coord for a in others], dtype=float)
                    distances = np.linalg.norm(coords - np.asarray(atom.coord, dtype=float), axis=1)
                    for pos in np.flatnonzero(distances <= max_dist):
                        other = others[int(pos)]
                        key = (int(target_res.id[1]), atom.get_name().strip(), int(other_res.id[1]), other.get_name().strip())
                        pairs[key] = (
                            round(float(distances[pos]), 2),
                            self._polar_pair_label(target_res, atom.get_name().strip(), other_res, other.get_name().strip()),
                        )
            return pairs, False

        def hydrogens_on(donor: Any, residue: Any) -> list[Any]:
            candidates = [
                a for a in residue.get_atoms()
                if _element(a) == "H"
            ]
            return [h for h in candidates if _distance(donor, h) <= 1.45]

        # Precompute all donors (D, H, residue) and acceptors in other residues.
        donors: list[tuple[Any, Any, Any]] = []
        acceptors: list[tuple[Any, Any]] = []
        acceptor_by_residue: dict[int, list[Any]] = {}
        for residue in residues:
            res_atoms = list(residue.get_atoms())
            h_atoms = [a for a in res_atoms if _element(a) == "H"]
            for atom in res_atoms:
                element = _element(atom)
                if element not in POLAR_ELEMENTS:
                    continue
                attached_h = hydrogens_on(atom, residue)
                for hydrogen in attached_h:
                    donors.append((atom, hydrogen, residue))
                # O/S can accept whether or not protonated; N must not be a donor N-H.
                if element in {"O", "S"} or not attached_h:
                    # A backbone/side-chain nitrogen with no H is left as a possible acceptor.
                    if not (element == "N" and attached_h):
                        acceptors.append((atom, residue))
                        acceptor_by_residue.setdefault(id(residue), []).append(atom)
            del h_atoms

        def consider(donor: Any, hydrogen: Any, donor_res: Any, acceptor: Any, acceptor_res: Any) -> None:
            d_a = _distance(donor, acceptor)
            if d_a > max_dist or donor_res is acceptor_res:
                return
            if donor_res is not target_res and acceptor_res is not target_res:
                return
            v_ha = np.asarray(donor.coord, dtype=float) - np.asarray(hydrogen.coord, dtype=float)
            v_ha2 = np.asarray(acceptor.coord, dtype=float) - np.asarray(hydrogen.coord, dtype=float)
            norm = float(np.linalg.norm(v_ha) * np.linalg.norm(v_ha2))
            if norm <= 0:
                return
            cosang = float(np.clip(np.dot(v_ha, v_ha2) / norm, -1.0, 1.0))
            angle = math.degrees(math.acos(cosang))
            if angle < min_angle:
                return
            key = (
                int(donor_res.id[1]), donor.get_name().strip(),
                int(acceptor_res.id[1]), acceptor.get_name().strip(),
            )
            existing = pairs.get(key)
            if existing is None or d_a < existing[0]:
                pairs[key] = (
                    round(d_a, 2),
                    self._polar_pair_label(donor_res, donor.get_name().strip(), acceptor_res, acceptor.get_name().strip()),
                )

        # Target as donor -> acceptors on other residues.
        for d_atom, h_atom, d_res in donors:
            if d_res is target_res:
                for a_atom, a_res in acceptors:
                    if a_res is not target_res:
                        consider(d_atom, h_atom, d_res, a_atom, a_res)
        # Target as acceptor <- donors on other residues.
        target_acceptors = acceptor_by_residue.get(id(target_res), [])
        for d_atom, h_atom, d_res in donors:
            if d_res is not target_res and target_acceptors:
                for a_atom in target_acceptors:
                    consider(d_atom, h_atom, d_res, a_atom, target_res)
        return pairs, True

    def _count_salt_bridges(self, chain: Any, target_res: Any) -> int:
        resname = _normalize_resname(_resname(target_res))
        if resname in POSITIVE_ATOMS:
            target_atoms = [a for a in target_res.get_atoms() if a.get_name().strip() in POSITIVE_ATOMS[resname]]
            partner_resnames = set(NEGATIVE_ATOMS)
            partner_atom_names = NEGATIVE_ATOMS
            target_charge = 1
        elif resname in NEGATIVE_ATOMS:
            target_atoms = [a for a in target_res.get_atoms() if a.get_name().strip() in NEGATIVE_ATOMS[resname]]
            partner_resnames = set(POSITIVE_ATOMS)
            partner_atom_names = POSITIVE_ATOMS
            target_charge = -1
        else:
            return 0
        if not target_atoms:
            return 0
        partner_residues: set[int] = set()
        for other in chain:
            if other is target_res or not _res_is_standard(other):
                continue
            other_name = _normalize_resname(_resname(other))
            if other_name not in partner_resnames:
                continue
            other_atoms = [
                a for a in other.get_atoms() if a.get_name().strip() in partner_atom_names[other_name]
            ]
            if any(
                _distance(atom, other_atom) <= SALT_BRIDGE_CUTOFF
                for atom in target_atoms for other_atom in other_atoms
            ):
                partner_residues.add(id(other))
        return len(partner_residues)

    def _pae_summary(
        self,
        chain: Any,
        target_res: Any,
        pae_path: Path | None,
        canonical_length: int | None,
    ) -> tuple[dict[str, Any], list[str]]:
        empty = {
            "pae_available": False,
            "pae_interface_contact_count": None,
            "pae_interface_mean": None,
            "pae_interface_min": None,
            "pae_interface_max": None,
            "pae_interface_flag": None,
            "pae_high_uncertainty_flag": None,
            "pae_method": None,
        }
        if not pae_path or not Path(pae_path).is_file():
            return empty, []
        warnings: list[str] = []
        try:
            payload = json.loads(Path(pae_path).read_text(encoding="utf-8"))
            if isinstance(payload, list):
                payload = payload[0]
            matrix = np.asarray(payload["predicted_aligned_error"], dtype=float)
        except Exception as exc:
            return empty, [f"PAE JSON 无法解析，已跳过界面判断：{exc}"]
        ca_residues = [r for r in chain if _res_is_standard(r) and "CA" in r]
        n = len(ca_residues)
        if matrix.ndim != 2 or matrix.shape[0] != matrix.shape[1]:
            return empty, ["PAE 矩阵不是方阵，已跳过界面判断"]
        if matrix.shape[0] != n or (canonical_length is not None and n != canonical_length):
            warnings.append(
                f"PAE 矩阵尺寸 {matrix.shape[0]} 与结构 CA 数 {n}/canonical 长度 {canonical_length} 不一致；"
                "该情况常见于分片模型，未强行套用 PAE。"
            )
            return empty, warnings
        try:
            target_idx = ca_residues.index(target_res)
        except ValueError:
            return empty, ["目标残基不在含 CA 的标准残基列表中，无法使用 PAE"]
        coords = np.asarray([res["CA"].coord for res in ca_residues], dtype=float)
        distances = np.linalg.norm(coords - coords[target_idx], axis=1)
        mask = (
            (distances <= float(self.cfg.pae_contact_cutoff_angstrom))
            & (np.abs(np.arange(n) - target_idx) >= int(self.cfg.pae_min_sequence_separation))
        )
        contacts = np.flatnonzero(mask)
        if len(contacts) == 0:
            return {
                **empty,
                "pae_available": True,
                "pae_interface_contact_count": 0,
                "pae_interface_flag": False,
                "pae_high_uncertainty_flag": False,
                "pae_method": "AFDB PAE, symmetric mean over sequence-separated Cα contacts ≤ cutoff",
            }, warnings
        values = 0.5 * (matrix[target_idx, contacts] + matrix[contacts, target_idx])
        mean = float(np.mean(values))
        max_value = float(np.max(values))
        return {
            "pae_available": True,
            "pae_interface_contact_count": int(len(contacts)),
            "pae_interface_mean": round(mean, 2),
            "pae_interface_min": round(float(np.min(values)), 2),
            "pae_interface_max": round(max_value, 2),
            "pae_interface_flag": True,
            "pae_high_uncertainty_flag": bool(
                mean > float(self.cfg.pae_interface_threshold)
                or max_value > float(self.cfg.pae_uncertainty_threshold)
            ),
            "pae_method": "AFDB PAE, symmetric mean over sequence-separated Cα contacts ≤ cutoff",
        }, warnings

    def extract(
        self,
        mapped: MappedStructure,
        query: MutationQuery,
        mut_structure_path: Path | str | None = None,
        *,
        wt_prepared_path: Path | str | None = None,
        ddg_value: float | None = None,
        ddg_method: str | None = None,
        geometry_relaxed: bool = False,
        mutagenesis_method: str | None = None,
        canonical_length: int | None = None,
        relax_stats: dict[str, Any] | None = None,
    ) -> StaticFeatureReport:
        if mut_structure_path is None:
            raise MutagenesisError(
                "必须提供真实构建的突变体坐标；拒绝回退到野生型结构来计算“突变特征”。"
            )
        mut_path = Path(mut_structure_path)
        if not mut_path.is_file():
            raise MutagenesisError(f"突变体坐标不存在：{mut_path}")
        warnings: list[str] = []
        raw_structure = StructureMapper.load_structure(mapped.structure_path)
        raw_chain = next(raw_structure.get_models())[mapped.chain_id]
        raw_target = _find_target(raw_chain, mapped)
        if _normalize_resname(_resname(raw_target)) != _normalize_resname(AA1_TO_3[query.wt_aa].upper()):
            raise MutagenesisError(
                f"原始结构目标残基 {_resname(raw_target)}{mapped.mapped_res_seq} "
                f"与输入 WT {query.wt_aa} 不符"
            )

        if mapped.plddt_available:
            plddt_target, plddt_local = self._extract_plddt(raw_chain, raw_target)
            confidence_available = True
            low_conf = bool(plddt_target is not None and plddt_target < float(self.cfg.plddt_low_threshold))
        else:
            plddt_target = plddt_local = None
            confidence_available = False
            low_conf = False
        rsa = self._calc_rsa(raw_structure, mapped, raw_target)
        rsa_class = "buried" if rsa < float(self.cfg.rsa_buried_cutoff) else "exposed"

        wt_hydrogen_path = Path(wt_prepared_path) if wt_prepared_path else Path(mapped.structure_path)
        if not wt_hydrogen_path.is_file():
            raise MutagenesisError(f"WT 加氢结构不存在：{wt_hydrogen_path}")
        wt_repaired = StructureMapper.load_structure(wt_hydrogen_path)
        wt_chain = next(wt_repaired.get_models())[mapped.chain_id]
        wt_res = _find_target(wt_chain, mapped)
        wt_clashes, wt_max, _ = self._steric_env(wt_chain, wt_res, collect_details=False)
        wt_hbonds, wt_h_geom = self._hbond_pairs(wt_chain, wt_res)
        wt_salt = self._count_salt_bridges(wt_chain, wt_res)

        mut_structure = StructureMapper.load_structure(mut_path)
        mut_chain = next(mut_structure.get_models())[mapped.chain_id]
        mut_res = _find_target(mut_chain, mapped)
        expected_mut_name = AA1_TO_3[query.mut_aa].upper()
        observed_mut_name = _resname(mut_res)
        if _normalize_resname(observed_mut_name) != _normalize_resname(expected_mut_name):
            raise MutagenesisError(
                f"突变体熔断：期望 {mapped.chain_id}:{mapped.mapped_res_seq} 为 {expected_mut_name}，"
                f"实际是 {observed_mut_name}。拒绝把 WT 坐标当作突变体。"
            )
        clashes, max_overlap, details = self._steric_env(mut_chain, mut_res, collect_details=True)
        hbonds, mut_h_geom = self._hbond_pairs(mut_chain, mut_res)
        mut_salt = self._count_salt_bridges(mut_chain, mut_res)
        hbond_delta = len(hbonds) - len(wt_hbonds)
        salt_delta = mut_salt - wt_salt
        if not (wt_h_geom and mut_h_geom):
            warnings.append(
                "至少一个结构没有可用的显式氢，氢键计数采用重原子极性接触代理，而非供体-H-受体几何判定。"
            )

        # Interface-like PAE uses the unmodified AF model; PDB has no pLDDT/PAE gate.
        pae_fields, pae_warnings = self._pae_summary(
            raw_chain, raw_target, mapped.pae_path, canonical_length
        )
        warnings.extend(pae_warnings)
        if any("不一致" in w or "无法解析" in w for w in pae_warnings):
            mapped.mapping_notes.extend(w for w in pae_warnings if w not in mapped.mapping_notes)

        tags: list[str] = []
        if not confidence_available:
            tags.append("结构置信度不可用（非 AlphaFold 模型）：不输出基于结构的风险概率。")
            warnings.append("结构来源没有 pLDDT；结构破坏特征仅作原始记录，不用于风险门控概率。")
        elif low_conf:
            assert plddt_target is not None
            tags.append(
                f"低置信度/潜在无序区（pLDDT={plddt_target:.1f} < {self.cfg.plddt_low_threshold:.0f}）："
                "结构特征降级，风险概率暂不输出；建议转交序列保守性、线形基序或磷酸化位点注释。"
            )
            warnings.append("目标位点低于 pLDDT 门控阈值；位阻/氢键原始值不应用于结构致病性结论。")
        else:
            if clashes > 0:
                tags.append(
                    f"突变体空间位阻冲突 {clashes} 对（WT {wt_clashes} 对，Δ={clashes - wt_clashes:+d}），"
                    f"最大范德华重叠 {max_overlap:.2f} Å"
                )
            if hbond_delta < 0:
                tags.append(f"局部氢键网络受损：净减少 {abs(hbond_delta)} 条（按目标残基关联计）")
            elif hbond_delta > 0:
                tags.append(f"局部氢键净增加 {hbond_delta} 条（不等同于功能增强）")
            if salt_delta < 0:
                tags.append(f"目标残基参与形成的盐桥净减少 {abs(salt_delta)} 个")
            if ddg_value is not None and ddg_value >= 1.5:
                tags.append(f"热力学去稳定预测（ΔΔG={ddg_value:.2f} kcal/mol，方法 {ddg_method or '未注明'}）")
            if pae_fields["pae_interface_flag"]:
                mean_pae = pae_fields["pae_interface_mean"]
                if mean_pae is not None and mean_pae <= float(self.cfg.pae_interface_threshold):
                    tags.append(
                        f"PAE 提示该位点与序列远端存在 {pae_fields['pae_interface_contact_count']} 个 Cα 接触"
                        f"（平均界面 PAE≈{mean_pae:.1f}，低不确定性；不直接证明变构/界面功能）。"
                    )
                else:
                    warnings.append(
                        f"PAE 远端接触的平均误差较高（{mean_pae}），界面判断不确定性大。"
                    )
        tags.append(
            "目标位点位于蛋白内部包埋核心区"
            if rsa_class == "buried"
            else "目标位点位于蛋白表面暴露区"
        )
        if not geometry_relaxed:
            tags.append("快速模式：突变侧链未经局部能量最小化，位阻/氢键可能高估；校准评分门控关闭。")
        if ddg_value is None:
            warnings.append("未接入 ΔΔG 预测器：热力学稳定性为 N/A，不是 0，也不能据此判断良性。")
        if not mapped.pae_path:
            warnings.append("无 PAE 文件：未进行结构域界面/域间刚性判断。")

        lost_keys = set(wt_hbonds) - set(hbonds)
        gained_keys = set(hbonds) - set(wt_hbonds)
        return StaticFeatureReport(
            plddt_target=plddt_target,
            plddt_local_mean=plddt_local,
            low_confidence_flag=low_conf,
            confidence_available=confidence_available,
            rsa=rsa,
            rsa_class=rsa_class,
            clash_count=clashes,
            wt_clash_count=wt_clashes,
            clash_delta=clashes - wt_clashes,
            max_clash_overlap=max_overlap,
            wt_max_clash_overlap=wt_max,
            hbond_wt_count=len(wt_hbonds),
            hbond_mut_count=len(hbonds),
            hbond_delta=hbond_delta,
            hbond_method="donor-H-acceptor_geometry" if (wt_h_geom and mut_h_geom) else "heavy_atom_polar_contact_proxy",
            hbond_geometry_valid=bool(wt_h_geom and mut_h_geom),
            hbond_lost=[f"{wt_hbonds[k][1]} ({wt_hbonds[k][0]:.2f} Å)" for k in sorted(lost_keys)],
            hbond_gained=[f"{hbonds[k][1]} ({hbonds[k][0]:.2f} Å)" for k in sorted(gained_keys)],
            salt_bridge_wt_count=wt_salt,
            salt_bridge_mut_count=mut_salt,
            salt_bridge_delta=salt_delta,
            ddg_kcal_mol=ddg_value,
            ddg_method=ddg_method,
            **pae_fields,
            evidence_tags=tags,
            clash_details=details,
            mutation_applied=True,
            observed_mutant_res_name=observed_mut_name,
            mutagenesis_method=mutagenesis_method,
            geometry_relaxed=geometry_relaxed,
            geometry_quality="relaxed_local" if geometry_relaxed else "unrelaxed_template",
            mutant_structure_path=mut_path,
            wt_prepared_path=wt_hydrogen_path,
            warnings=warnings,
            extractor_version=__version__,
            parameters={
                "neighbor_radius_angstrom": self.cfg.neighbor_radius_angstrom,
                "clash_search_radius_angstrom": self.cfg.clash_search_radius_angstrom,
                "clash_tolerance_angstrom": self.cfg.clash_tolerance_angstrom,
                "hbond_distance_max_angstrom": self.cfg.hbond_distance_max_angstrom,
                "hbond_angle_min_deg": self.cfg.hbond_angle_min_deg,
                "plddt_low_threshold": self.cfg.plddt_low_threshold,
                "rsa_buried_cutoff": self.cfg.rsa_buried_cutoff,
                "rsa_algorithm": "Shrake-Rupley via Biopython (probe 1.4 Å, 100 points, Tien max ASA)",
                "pae_contact_cutoff_angstrom": self.cfg.pae_contact_cutoff_angstrom,
                "pae_min_sequence_separation": self.cfg.pae_min_sequence_separation,
                "salt_bridge_cutoff_angstrom": SALT_BRIDGE_CUTOFF,
                "clash_details_truncated_to": 100,
                "relaxation": relax_stats or {},
            },
        )
