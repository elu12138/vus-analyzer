from __future__ import annotations

import re

from conftest import write_ca_pdb
from vus_analyzer.config import load_thresholds
from vus_analyzer.reporting.generator import ReportGenerator
from vus_analyzer.schemas import (
    DynamicFeatureReport,
    FunctionalSite,
    MappedStructure,
    MutationQuery,
    PdbCrossCheck,
    StaticFeatureReport,
    VariantMetadata,
)


def _fixtures(tmp_path):
    p = write_ca_pdb(tmp_path / "tiny_structure.pdb", "ACDEFGHIKLMN", list(range(1, 13)))
    query = MutationQuery(gene="TEST", wt_aa="F", pos=5, mut_aa="Y")
    metadata = VariantMetadata(
        query=query, uniprot_id="P00000", entry_name="TEST_HUMAN",
        protein_name="Synthetic test protein", canonical_seq="ACDEFGHIKLMN",
        functional_sites=[FunctionalSite(type="Binding site", start=5, end=5, description="test site")],
        clinvar_significance="Pathogenic", clinvar_review_status="reviewed by expert panel",
        clinvar_review_stars=3, clinvar_last_evaluated="2026-01-01",
        hgvs_c="NM_000000.1:c.1T>A", hgvs_p="p.Phe5Tyr", rsid="rs1",
        source_urls={"uniprot": "https://example.test/uniprot", "alphafold": "https://example.test/af"},
        retrieved_at="2026-01-01T00:00:00+00:00", retrieval_warnings=["test warning"],
    )
    mapped = MappedStructure(
        source="AlphaFoldDB", structure_path=p, chain_id="A", mapped_res_seq=5,
        source_uniprot_pos=5, wt_aa_in_canonical="F", wt_aa_in_structure="F",
        alignment_identity=1.0, alignment_coverage=1.0, mapping_method="test",
        structure_version="vtest", plddt_available=True,
    )
    parameters = load_thresholds().geometry.model_dump()
    parameters["relaxation"] = {}
    features = StaticFeatureReport(
        plddt_target=88.5, plddt_local_mean=86.2, confidence_available=True,
        low_confidence_flag=False, rsa=0.1, rsa_class="buried",
        clash_count=1, wt_clash_count=0, clash_delta=1, max_clash_overlap=0.5,
        hbond_wt_count=2, hbond_mut_count=1, hbond_delta=-1,
        hbond_method="donor-H-acceptor_geometry", hbond_geometry_valid=True,
        hbond_lost=["SER5:OG — ASP9:OD1 (2.80 Å)"], hbond_gained=[],
        salt_bridge_wt_count=1, salt_bridge_mut_count=0, salt_bridge_delta=-1,
        pae_available=True, pae_interface_contact_count=2, pae_interface_mean=8.0,
        pae_interface_min=5.0, pae_interface_max=11.0,
        pae_interface_flag=True, pae_high_uncertainty_flag=False,
        geometry_relaxed=True, geometry_quality="relaxed_local",
        mutation_applied=True, observed_mutant_res_name="TYR",
        mutagenesis_method="test mutant builder",
        evidence_tags=["测试证据标签", "位点位于蛋白内部包埋核心区"],
        warnings=["测试 warning"], parameters=parameters,
        mutant_structure_path=p, wt_prepared_path=p,
        extractor_version="test",
    )
    return metadata, mapped, features


def test_report_is_single_file_offline_and_embeds_3dmol(tmp_path):
    metadata, mapped, features = _fixtures(tmp_path)
    output = tmp_path / "report.html"
    dynamic = DynamicFeatureReport(
        simulation_ns=0.001,
        local_rmsd_wt_nm=0.01, local_rmsd_mut_nm=0.02,
        wt_mean_hbonds=2.0, mut_mean_hbonds=1.0,
        wt_hbond_occupancy=0.8, mut_hbond_occupancy=0.4,
        replicates=1, notes=["动态测试注释"],
    )
    pdb_check = PdbCrossCheck(
        pdb_id="2OCJ", title="Human p53 core domain in the absence of DNA",
        method="X-ray", resolution_angstrom=2.05, revision_date="2023-08-30",
        source_url="https://www.rcsb.org/structure/2OCJ", structure_path=mapped.structure_path,
        chain_id="A", mapped_res_seq=5, source_uniprot_pos=5, wt_aa_in_structure="F",
        alignment_identity=1.0, alignment_coverage=0.5,
        sifts_uniprot_start=1, sifts_uniprot_end=12, sifts_chain_identity=1.0,
        sifts_coverage=0.55, sifts_url="https://www.ebi.ac.uk/pdbe/api/mappings/uniprot/2ocj",
        notes=["PDB 测试注释"],
    )
    report = ReportGenerator().generate(
        metadata, mapped, features, output,
        dynamic_features=dynamic,
        pdb_crosscheck=pdb_check,
        provenance={"duration_seconds": 1.2, "af_model": {"entry_id": "AF-P00000-F1", "tool_used": "test"}},
    )
    html = report.read_text(encoding="utf-8")
    assert len(html) > 500_000
    assert "3Dmol" in html
    assert "$3Dmol" in html
    assert not re.search(r"<script[^>]+src=", html, flags=re.IGNORECASE)
    assert "http://" not in html[:10000]  # no external head resources; data URLs are inline
    assert "TEST p.Phe5Tyr" in html
    assert "仅供科研" in html and "不构成临床诊断" in html
    assert "测试证据标签" in html
    assert "SER5:OG" in html
    assert "测试 warning" in html
    assert "Tier 2 短时显式溶剂 MD" in html
    assert "动态测试注释" in html
    assert "实验 PDB 结构交叉校验" in html
    assert "PDB 2OCJ" in html and "PDB 测试注释" in html
    assert "Undefined" not in html and "jinja2.exceptions" not in html
    assert '<script id="viewer-config" type="application/json">' in html
    # No raw template block syntax leaked into the output.
    assert "{%" not in html and "{{" not in html


def test_generator_escapes_script_terminators_and_is_atomic(tmp_path):
    metadata, mapped, features = _fixtures(tmp_path)
    output = tmp_path / "x" / "report.html"
    rep = ReportGenerator()
    assert "</script>" not in rep._safe_inline_text("abc</script><script>x")
    rep.generate(metadata, mapped, features, output)
    assert output.is_file()
    assert not output.with_suffix(".html.part").exists()
