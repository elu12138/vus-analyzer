"""Trajectory metrics for the optional Tier 2 MD bridge."""

from __future__ import annotations

import math
from pathlib import Path
from typing import Any

import numpy as np

from vus_analyzer.errors import OptionalDependencyError, VusAnalyzerError
from vus_analyzer.schemas import DynamicFeatureReport

HBOND_DISTANCE_MAX_ANGSTROM = 3.5
HBOND_ANGLE_MIN_DEG = 120.0
POLAR = {"N", "O", "S"}
LOCAL_RADIUS_ANGSTROM = 5.0


def _require_mdtraj() -> Any:
    try:
        import mdtraj as md
    except Exception as exc:  # pragma: no cover - optional dependency
        raise OptionalDependencyError(
            "Tier 2 MD 轨迹分析需要 mdtraj。请执行: pip install 'mdtraj>=1.9'。原始错误: " + str(exc)
        ) from exc
    return md


def _target_residue_index(topology: Any, res_seq: int) -> int:
    candidate_residues = {
        atom.residue.index
        for atom in topology.atoms
        if atom.residue.is_protein and atom.residue.resSeq == int(res_seq)
    }
    if len(candidate_residues) != 1:
        raise VusAnalyzerError(
            f"MD 拓扑中找不到唯一的蛋白残基 resSeq={res_seq}（候选 {sorted(candidate_residues)}）"
        )
    return int(next(iter(candidate_residues)))


def _prepare_hbond_topology(topology: Any, res_seq: int) -> dict[str, Any]:
    """Precompute protein donor/acceptor atom indices for geometric H-bond counting."""
    protein_atoms = [atom for atom in topology.atoms if atom.residue.is_protein]
    protein_index = {atom.index for atom in protein_atoms}
    target_res_idx = _target_residue_index(topology, res_seq)
    attached_h: dict[int, list[int]] = {}
    for atom1, atom2 in topology.bonds:
        for heavy, other in ((atom1, atom2), (atom2, atom1)):
            if other.element is None or atom1.element is None:
                continue
            if other.element.symbol == "H" and heavy.index in protein_index and heavy.element is not None and heavy.element.symbol in POLAR:
                attached_h.setdefault(heavy.index, []).append(other.index)

    def residue_idx(atom: Any) -> int:
        return int(atom.residue.index)

    target_donors: list[tuple[int, int, str, int, str]] = []
    target_acceptors: list[tuple[int, str, int, str]] = []
    other_donors: list[tuple[int, int, str, int, str, str]] = []
    other_acceptors: list[tuple[int, str, int, str, str]] = []
    for atom in protein_atoms:
        element = atom.element.symbol if atom.element is not None else ""
        if element not in POLAR:
            continue
        hydrogens = attached_h.get(atom.index, [])
        is_target = atom.residue.index == target_res_idx
        is_acceptor = element in {"O", "S"} or not hydrogens
        if is_target:
            for h_idx in hydrogens:
                target_donors.append(
                    (atom.index, h_idx, atom.name, int(atom.residue.index), atom.residue.name)
                )
            if is_acceptor:
                target_acceptors.append((atom.index, atom.name, int(atom.residue.index), atom.residue.name))
        else:
            for h_idx in hydrogens:
                other_donors.append(
                    (atom.index, h_idx, atom.name, int(atom.residue.index), atom.residue.name, atom.residue.name)
                )
            if is_acceptor:
                other_acceptors.append(
                    (atom.index, atom.name, int(atom.residue.index), atom.residue.name, atom.residue.name)
                )
    return {
        "target_res_idx": target_res_idx,
        "target_donors": target_donors,
        "target_acceptors": target_acceptors,
        "other_donors": other_donors,
        "other_acceptors": other_acceptors,
    }


def _angle_degrees(d: np.ndarray, h: np.ndarray, a: np.ndarray) -> float:
    v1 = d - h
    v2 = a - h
    denom = float(np.linalg.norm(v1) * np.linalg.norm(v2))
    if denom <= 0:
        return 0.0
    cosine = float(np.clip(np.dot(v1, v2) / denom, -1.0, 1.0))
    return math.degrees(math.acos(cosine))


def _frame_hbonds(coords_angstrom: np.ndarray, topo: dict[str, Any]) -> set[tuple[int, int]]:
    """Return unique (donor heavy index, acceptor index) H-bonds involving target."""
    pairs: set[tuple[int, int]] = set()

    def is_hbond(d_idx: int, h_idx: int, a_idx: int) -> bool:
        d, h, a = coords_angstrom[d_idx], coords_angstrom[h_idx], coords_angstrom[a_idx]
        if float(np.linalg.norm(d - a)) > HBOND_DISTANCE_MAX_ANGSTROM:
            return False
        return _angle_degrees(d, h, a) >= HBOND_ANGLE_MIN_DEG

    for d_idx, h_idx, _dname, _dres, _dresname in topo["target_donors"]:
        for a_idx, _aname, _ares, _aresname, _aresname2 in topo["other_acceptors"]:
            if is_hbond(d_idx, h_idx, a_idx):
                pairs.add((d_idx, a_idx))
    for d_idx, h_idx, _dname, _dres, _dresname, _dresname2 in topo["other_donors"]:
        for a_idx, _aname, _ares, _aresname in topo["target_acceptors"]:
            if is_hbond(d_idx, h_idx, a_idx):
                pairs.add((d_idx, a_idx))
    return pairs


def analyze_one(
    topology_pdb: Path | str,
    trajectory_dcd: Path | str,
    *,
    res_seq: int,
    local_radius_angstrom: float = LOCAL_RADIUS_ANGSTROM,
) -> dict[str, Any]:
    md = _require_mdtraj()
    top_path, dcd_path = Path(topology_pdb), Path(trajectory_dcd)
    if not top_path.is_file() or not dcd_path.is_file():
        raise VusAnalyzerError(f"MD 轨迹或拓扑缺失：{top_path} / {dcd_path}")
    trajectory = md.load_dcd(str(dcd_path), top=str(top_path))
    if trajectory.n_frames < 1:
        raise VusAnalyzerError("MD 轨迹没有帧，无法计算动态特征")
    ca_indices = trajectory.topology.select("protein and name CA")
    target_res_idx = _target_residue_index(trajectory.topology, res_seq)
    target_candidates = [
        int(atom.index)
        for atom in trajectory.topology.atoms
        if atom.name == "CA" and atom.residue.index == target_res_idx
    ]
    if len(target_candidates) != 1:
        raise VusAnalyzerError(f"MD 拓扑中目标残基 {res_seq} 没有唯一 CA")
    target_ca_global = target_candidates[0]
    if target_ca_global not in set(int(i) for i in ca_indices):
        raise VusAnalyzerError("目标 CA 不在 mdtraj 的 protein CA 选择中")
    xyz_nm = trajectory.xyz
    reference = xyz_nm[0]
    target_coord = reference[target_ca_global]
    ca_coords = reference[ca_indices]
    distances_nm = np.linalg.norm(ca_coords - target_coord, axis=1)
    local_ca = ca_indices[distances_nm <= float(local_radius_angstrom) / 10.0]
    if len(local_ca) < 3:
        local_ca = np.asarray([target_ca_global])
    local_ca = np.asarray(local_ca, dtype=int)
    # Local RMSD: best-fit superpose on local CA and report RMSD (nm).
    rmsd_nm = md.rmsd(trajectory, trajectory, frame=0, atom_indices=local_ca, precentered=False)
    rmsf_nm = md.rmsf(trajectory, trajectory, frame=0, atom_indices=local_ca)
    hbond_topo = _prepare_hbond_topology(trajectory.topology, res_seq)
    counts: list[int] = []
    pair_occurrences: dict[tuple[int, int], int] = {}
    for frame in range(trajectory.n_frames):
        coords_angstrom = xyz_nm[frame] * 10.0
        frame_pairs = _frame_hbonds(coords_angstrom, hbond_topo)
        counts.append(len(frame_pairs))
        for pair in frame_pairs:
            pair_occurrences[pair] = pair_occurrences.get(pair, 0) + 1
    occupancy = (
        float(np.mean([n / trajectory.n_frames for n in pair_occurrences.values()]))
        if pair_occurrences
        else 0.0
    )
    return {
        "n_frames": int(trajectory.n_frames),
        "local_ca_count": int(len(local_ca)),
        "local_rmsd_nm": [round(float(v), 4) for v in np.asarray(rmsd_nm).ravel()],
        "local_rmsd_mean_nm": round(float(np.mean(rmsd_nm)), 5),
        "local_rmsd_max_nm": round(float(np.max(rmsd_nm)), 5),
        "local_rmsf_mean_nm": round(float(np.mean(rmsf_nm)), 5),
        "local_rmsf_max_nm": round(float(np.max(rmsf_nm)), 5),
        "mean_hbonds": round(float(np.mean(counts)), 3) if counts else 0.0,
        "min_hbonds": int(np.min(counts)) if counts else 0,
        "max_hbonds": int(np.max(counts)) if counts else 0,
        "hbond_occupancy_mean": round(occupancy, 4),
        "unique_hbond_pairs": int(len(pair_occurrences)),
        "atoms_in_topology": int(trajectory.topology.n_atoms),
    }


class TrajectoryAnalyzer:
    """Analyze WT and mutant trajectories with the same local metric definitions."""

    def compare_wt_mut(
        self,
        *,
        wt_top: Path | str,
        wt_dcd: Path | str,
        mut_top: Path | str,
        mut_dcd: Path | str,
        res_seq: int,
        simulation_ns: float | None = None,
        clash_resolved_after_relax: bool | None = None,
    ) -> DynamicFeatureReport:
        wt = analyze_one(wt_top, wt_dcd, res_seq=res_seq)
        mut = analyze_one(mut_top, mut_dcd, res_seq=res_seq)
        return DynamicFeatureReport(
            method="short_explicit_solvent_md (AMBER14/TIP3P, OpenMM; exploratory)",
            simulation_ns=simulation_ns,
            local_rmsd_wt_nm=wt["local_rmsd_mean_nm"],
            local_rmsd_mut_nm=mut["local_rmsd_mean_nm"],
            wt_mean_hbonds=wt["mean_hbonds"],
            mut_mean_hbonds=mut["mean_hbonds"],
            wt_hbond_occupancy=wt["hbond_occupancy_mean"],
            mut_hbond_occupancy=mut["hbond_occupancy_mean"],
            replicates=1,
            notes=[
                "单次探索性短时 MD，≠平衡采样，不能作为临床或功能结论。",
                "局部 RMSD/RMSF 在距目标 CA 5 Å 内的蛋白 Cα 集合上计算（以首帧局部 Cα 叠合）。",
                "动态氢键为目标准残基关联的供体-H-受体几何计数：D–A≤3.5 Å、角≥120°。",
                "Occupancy 为该轨迹中至少出现过一次的目标关联氢键对的平均帧占比。",
                "WT 与突变体系统分别溶剂化并独立构建；轨迹长度与平衡有限。",
            ],
            raw_metrics={
                "wt": wt,
                "mut": mut,
                "clash_resolved_after_relax": clash_resolved_after_relax,
            },
        )
