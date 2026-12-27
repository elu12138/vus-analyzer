"""Configuration loading for scientific thresholds."""

from __future__ import annotations

from pathlib import Path

import yaml
from pydantic import BaseModel, ConfigDict, Field


class _Cfg(BaseModel):
    model_config = ConfigDict(extra="ignore")


class GeometryThresholds(_Cfg):
    neighbor_radius_angstrom: float = 5.0
    clash_search_radius_angstrom: float = 5.0
    clash_tolerance_angstrom: float = 0.4
    hbond_distance_max_angstrom: float = 3.5
    hbond_angle_min_deg: float = 120.0
    plddt_low_threshold: float = 50.0
    plddt_high_threshold: float = 70.0
    rsa_buried_cutoff: float = 0.2
    pae_contact_cutoff_angstrom: float = 8.0
    pae_min_sequence_separation: int = 12
    pae_interface_threshold: float = 15.0
    pae_uncertainty_threshold: float = 25.0


class RelaxationThresholds(_Cfg):
    radius_angstrom: float = 8.0
    max_iterations: int = 350
    restraint_k_kj_mol_nm2: float = 100000.0
    nonbonded_cutoff_nm: float = 1.2


class ScoringThresholds(_Cfg):
    ddg_destabilizing_kcal_mol: float = 1.5
    gray_zone_low: float = 0.35
    gray_zone_high: float = 0.65
    require_relaxed_geometry: bool = True
    plddt_gate_threshold: float = 50.0
    allowed_missing_fraction: float = 0.5


class MDThresholds(_Cfg):
    prod_ns: float = 5.0
    solvent_padding_nm: float = 0.8
    ionic_strength_molar: float = 0.15
    friction_per_ps: float = 1.0
    timestep_fs: float = 2.0
    temperature_k: float = 300.0
    nvt_ps: float = 2.0
    npt_ps: float = 5.0
    minimize_iterations: int = 500
    trajectory_frames: int = 30
    random_seed: int = 2024
    threads: int = 8


class ThresholdConfig(_Cfg):
    version: int = 1
    geometry: GeometryThresholds = Field(default_factory=GeometryThresholds)
    relaxation: RelaxationThresholds = Field(default_factory=RelaxationThresholds)
    scoring: ScoringThresholds = Field(default_factory=ScoringThresholds)
    md: MDThresholds = Field(default_factory=MDThresholds)


def default_thresholds_path() -> Path:
    candidates = [
        Path.cwd() / "configs" / "thresholds.yaml",
        Path(__file__).resolve().parents[2] / "configs" / "thresholds.yaml",
    ]
    for candidate in candidates:
        if candidate.is_file():
            return candidate
    return candidates[-1]


def load_thresholds(path: Path | str | None = None) -> ThresholdConfig:
    cfg_path = Path(path) if path is not None else default_thresholds_path()
    if not cfg_path.is_file():
        return ThresholdConfig()
    payload = yaml.safe_load(cfg_path.read_text(encoding="utf-8")) or {}
    return ThresholdConfig.model_validate(payload)
