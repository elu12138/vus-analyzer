from __future__ import annotations

import json
import shutil
import tempfile
from pathlib import Path

import pytest

from vus_analyzer.errors import AmbiguousVariantError
from vus_analyzer.pipeline import MDMode, PipelineOptions, VUSPipeline
from vus_analyzer.retrieval.aggregator import VariantResolver
from vus_analyzer.retrieval.client import CachedAPIClient


@pytest.mark.live
@pytest.mark.slow
def test_live_tp53_r175h_end_to_end():
    root = Path(__file__).resolve().parents[1]
    (root / ".tmp").mkdir(exist_ok=True)
    # Deliberately short work path: Windows legacy MAX_PATH can still bite very long
    # pytest tmp paths even when long-path APIs are enabled for Python itself.
    work = Path(tempfile.mkdtemp(prefix="live-", dir=root / ".tmp"))
    options = PipelineOptions(
        work_dir=work,
        weights_yaml=None,
        md_mode=MDMode.RELAX,
        generate_html=True,
        pdb_id="2OCJ",
    )
    pipeline = VUSPipeline(options)
    result = pipeline.run("TP53 R175H")
    assert result.metadata.uniprot_id == "P04637"
    assert result.metadata.clinvar_significance and "Pathogenic" in result.metadata.clinvar_significance
    assert result.mapped.mapped_res_seq == 175
    assert result.mapped.wt_aa_in_structure == "R"
    assert result.mapped.alignment_identity == 1.0
    assert result.features.mutation_applied is True
    assert result.features.observed_mutant_res_name == "HIS"
    assert result.features.geometry_relaxed is True
    assert result.features.plddt_target is not None and result.features.plddt_target > 90
    assert result.features.hbond_geometry_valid is True
    assert result.features.clash_count >= 0
    assert result.pdb_crosscheck is not None
    assert result.pdb_crosscheck.pdb_id == "2OCJ"
    assert result.pdb_crosscheck.chain_id == "A"
    assert result.pdb_crosscheck.mapped_res_seq == 175
    assert result.pdb_crosscheck.wt_aa_in_structure == "R"
    assert result.pdb_crosscheck.resolution_angstrom == pytest.approx(2.05)
    assert result.pdb_crosscheck.alignment_identity > 0.99
    assert result.pdb_crosscheck.alignment_coverage > 0.45
    assert result.pdb_crosscheck.sifts_uniprot_start <= 175 <= result.pdb_crosscheck.sifts_uniprot_end
    assert result.score_result is None
    assert result.report_path is not None and result.report_path.is_file()
    html = result.report_path.read_text(encoding="utf-8")
    assert "TP53 p.Arg175His" in html and "$3Dmol" in html
    assert "实验 PDB 结构交叉校验" in html and "PDB 2OCJ" in html
    summary = json.loads(result.summary_json_path.read_text(encoding="utf-8"))
    assert summary["calibrated_score"] is None
    assert summary["pdb_crosscheck"]["pdb_id"] == "2OCJ"
    assert summary["metadata"]["query"]["gene"] == "TP53"
    shutil.rmtree(work, ignore_errors=True)


@pytest.mark.live
def test_live_rsid_ambiguity_refused_and_mane_hgvs_normalized(tmp_path):
    client = CachedAPIClient(cache_dir=tmp_path / "cache")
    resolver = VariantResolver(client)
    with pytest.raises(AmbiguousVariantError) as excinfo:
        resolver.resolve_input("rs28934578")
    assert len(excinfo.value.candidates) >= 2

    query = resolver.resolve_input("NM_000546.6:c.524G>A")
    assert query.gene == "TP53"
    assert (query.wt_aa, query.pos, query.mut_aa) == ("R", 175, "H")
    assert query.transcript_id == "NM_000546.6"
