"""Typed contracts passed between retrieval, mapping, features and reporting."""

from __future__ import annotations

from pathlib import Path
from typing import Any, Literal

from pydantic import BaseModel, ConfigDict, Field, field_validator, model_validator

STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")
AA3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}
AA1_TO_3 = {v: k.title() for k, v in AA3_TO_1.items()}


class Contract(BaseModel):
    """Strict-by-default base for persisted scientific contracts."""

    model_config = ConfigDict(extra="ignore", validate_assignment=True)


class MutationQuery(Contract):
    gene: str
    wt_aa: str
    pos: int = Field(ge=1)
    mut_aa: str
    transcript_id: str | None = None
    rsid: str | None = None
    hgvs_c: str | None = None
    input_spec: str | None = None

    @field_validator("gene")
    @classmethod
    def _gene(cls, value: str) -> str:
        value = value.strip().upper()
        if not value or any(ch.isspace() for ch in value):
            raise ValueError("gene must be a non-empty gene symbol without spaces")
        return value

    @field_validator("wt_aa", "mut_aa")
    @classmethod
    def _aa(cls, value: str) -> str:
        value = value.strip().upper()
        if value not in STANDARD_AA:
            raise ValueError(f"{value!r} is not a standard one-letter amino acid")
        return value

    @field_validator("transcript_id", "rsid", "hgvs_c", "input_spec")
    @classmethod
    def _strip_optional(cls, value: str | None) -> str | None:
        return value.strip() if isinstance(value, str) and value.strip() else None

    @model_validator(mode="after")
    def _nonsynonymous(self) -> "MutationQuery":
        if self.wt_aa == self.mut_aa:
            raise ValueError("wild-type and mutant amino acids must differ")
        return self

    @property
    def protein_change_1(self) -> str:
        return f"{self.wt_aa}{self.pos}{self.mut_aa}"

    @property
    def protein_change_3(self) -> str:
        return f"{AA1_TO_3[self.wt_aa]}{self.pos}{AA1_TO_3[self.mut_aa]}"

    @property
    def protein_hgvs(self) -> str:
        return f"p.{self.protein_change_3}"

    @property
    def label(self) -> str:
        return f"{self.gene} {self.protein_hgvs}"

    @property
    def tag(self) -> str:
        return f"{self.gene}_{self.protein_change_1}"


class FunctionalSite(Contract):
    type: str
    start: int
    end: int
    description: str = ""
    ligand: str | None = None

    def covers(self, pos: int) -> bool:
        return self.start <= pos <= self.end


class VariantMetadata(Contract):
    query: MutationQuery
    uniprot_id: str
    entry_name: str | None = None
    protein_name: str | None = None
    canonical_seq: str = Field(min_length=1)
    functional_sites: list[FunctionalSite] = Field(default_factory=list)

    # Clinical / population annotations are optional: absence is not evidence of benignity.
    clinvar_significance: str | None = None
    clinvar_review_status: str | None = None
    clinvar_review_stars: int | None = Field(default=None, ge=0, le=4)
    clinvar_last_evaluated: str | None = None
    clinvar_variation_id: str | None = None
    clinvar_accession: str | None = None
    clinvar_conflicts: bool | None = None
    clinvar_conditions: list[str] = Field(default_factory=list)
    clinvar_rcv_accessions: list[str] = Field(default_factory=list)
    clinvar_related_pmids: list[str] = Field(default_factory=list)
    clinvar_record_url: str | None = None
    gnomad_af: float | None = Field(default=None, ge=0.0, le=1.0)
    gnomad_popmax_af: float | None = Field(default=None, ge=0.0, le=1.0)
    gnomad_source: str | None = None
    alphamissense_score: float | None = Field(default=None, ge=0.0, le=1.0)
    alphamissense_class: str | None = None
    revel_score: float | None = Field(default=None, ge=0.0, le=1.0)
    rsid: str | None = None
    hgvs_c: str | None = None
    hgvs_p: str | None = None
    genomic_hg38: str | None = None
    transcript_id: str | None = None
    uniprot_entry_version: int | None = None
    uniprot_annotation_date: str | None = None
    source_urls: dict[str, str] = Field(default_factory=dict)
    retrieval_warnings: list[str] = Field(default_factory=list)
    retrieved_at: str | None = None


class ClashDetail(Contract):
    target_atom: str
    target_res_name: str
    neighbor_res_seq: int
    neighbor_res_name: str
    neighbor_chain: str
    neighbor_atom: str
    distance: float
    overlap: float
    coord_target: list[float]
    coord_neighbor: list[float]


class MappedStructure(Contract):
    source: Literal["AlphaFoldDB", "PDB"]
    structure_path: Path
    pae_path: Path | None = None
    chain_id: str
    mapped_res_seq: int
    mapped_insertion_code: str = ""
    source_uniprot_pos: int
    wt_aa_in_canonical: str
    wt_aa_in_structure: str
    alignment_identity: float = Field(ge=0.0, le=1.0)
    alignment_coverage: float = Field(ge=0.0, le=1.0)
    mapping_method: str
    structure_version: str | None = None
    source_url: str | None = None
    plddt_available: bool = False
    mapping_notes: list[str] = Field(default_factory=list)


class PdbCrossCheck(Contract):
    """Optional experimental-structure residue check kept separate from the primary model."""

    pdb_id: str
    title: str | None = None
    method: str | None = None
    resolution_angstrom: float | None = None
    revision_date: str | None = None
    source_url: str
    structure_path: Path
    chain_id: str
    mapped_res_seq: int
    mapped_insertion_code: str = ""
    source_uniprot_pos: int
    wt_aa_in_structure: str
    alignment_identity: float = Field(ge=0.0, le=1.0)
    alignment_coverage: float = Field(ge=0.0, le=1.0)
    sifts_uniprot_start: int | None = None
    sifts_uniprot_end: int | None = None
    sifts_chain_identity: float | None = Field(default=None, ge=0.0, le=1.0)
    sifts_coverage: float | None = Field(default=None, ge=0.0, le=1.0)
    sifts_url: str
    notes: list[str] = Field(default_factory=list)


class StaticFeatureReport(Contract):
    plddt_target: float | None = None
    plddt_local_mean: float | None = None
    low_confidence_flag: bool = False
    confidence_available: bool = False
    rsa: float | None = Field(default=None, ge=0.0, le=1.0)
    rsa_class: str | None = None
    clash_count: int = Field(default=0, ge=0)
    wt_clash_count: int = Field(default=0, ge=0)
    clash_delta: int = 0
    max_clash_overlap: float = Field(default=0.0, ge=0.0)
    wt_max_clash_overlap: float = Field(default=0.0, ge=0.0)
    hbond_wt_count: int = Field(default=0, ge=0)
    hbond_mut_count: int = Field(default=0, ge=0)
    hbond_delta: int = 0
    hbond_method: str = "unavailable"
    hbond_geometry_valid: bool = False
    hbond_lost: list[str] = Field(default_factory=list)
    hbond_gained: list[str] = Field(default_factory=list)
    salt_bridge_wt_count: int | None = None
    salt_bridge_mut_count: int | None = None
    salt_bridge_delta: int | None = None
    ddg_kcal_mol: float | None = None
    ddg_method: str | None = None
    pae_available: bool = False
    pae_interface_contact_count: int | None = None
    pae_interface_mean: float | None = None
    pae_interface_min: float | None = None
    pae_interface_max: float | None = None
    pae_interface_flag: bool | None = None
    pae_high_uncertainty_flag: bool | None = None
    pae_method: str | None = None
    evidence_tags: list[str] = Field(default_factory=list)
    clash_details: list[ClashDetail] = Field(default_factory=list)
    mutation_applied: bool = False
    observed_mutant_res_name: str | None = None
    mutagenesis_method: str | None = None
    geometry_relaxed: bool = False
    geometry_quality: str = "unknown"
    mutant_structure_path: Path | None = None
    wt_prepared_path: Path | None = None
    warnings: list[str] = Field(default_factory=list)
    extractor_version: str = "0.2.0"
    parameters: dict[str, Any] = Field(default_factory=dict)


class ScoreResult(Contract):
    model_name: str
    structural_risk_score: float | None = Field(default=None, ge=0.0, le=1.0)
    risk_tier: str
    gate_passed: bool
    gate_reason: str
    logit: float | None = None
    threshold: float | None = None
    feature_contributions_log_odds: dict[str, float] = Field(default_factory=dict)
    warnings: list[str] = Field(default_factory=list)
    model_metadata: dict[str, Any] = Field(default_factory=dict)


class DynamicFeatureReport(Contract):
    method: str = "short_explicit_solvent_md"
    simulation_ns: float | None = None
    local_rmsd_wt_nm: float | None = None
    local_rmsd_mut_nm: float | None = None
    wt_mean_hbonds: float | None = None
    mut_mean_hbonds: float | None = None
    wt_hbond_occupancy: float | None = Field(default=None, ge=0.0, le=1.0)
    mut_hbond_occupancy: float | None = Field(default=None, ge=0.0, le=1.0)
    replicates: int | None = None
    notes: list[str] = Field(default_factory=list)
    raw_metrics: dict[str, Any] = Field(default_factory=dict)
