from __future__ import annotations

from pathlib import Path
from urllib.parse import unquote

import pytest
import requests

from vus_analyzer.errors import AmbiguousVariantError, RetrievalError, VariantResolutionError
from vus_analyzer.retrieval.aggregator import (
    MYVARIANT_VARIANT_URL,
    UNIPROT_SEARCH_URL,
    VEP_HGVS_URL,
    VariantResolver,
    review_stars,
)
from vus_analyzer.retrieval.client import CachedAPIClient
from vus_analyzer.schemas import MutationQuery


def _entry():
    # Only positions 1..195 are needed for resolution tests; position 175 is R.
    sequence = "A" * 174 + "R" + "A" * 20
    return {
        "primaryAccession": "P04637",
        "uniProtkbId": "P53_HUMAN",
        "sequence": {"value": sequence},
        "proteinDescription": {"recommendedName": {"fullName": {"value": "Cellular tumor antigen p53"}}},
        "features": [],
        "entryAudit": {"entryVersion": 316, "lastAnnotationUpdateDate": "2026-11-04"},
    }


class FakeClient:
    def __init__(self, *, variant_response=None, myvariant_hits=None, vep_response=None):
        self.variant_response = variant_response
        self.myvariant_hits = myvariant_hits or []
        self.vep_response = vep_response
        self.calls: list[tuple[str, dict | None]] = []

    def get_json(self, url, params=None, timeout=None, headers=None):
        self.calls.append((url, params))
        if url == UNIPROT_SEARCH_URL:
            return {"results": [_entry()]}
        if url.startswith(MYVARIANT_VARIANT_URL.split("{")[0]):
            return self.variant_response
        if url.startswith("https://myvariant.info/v1/query"):
            return {"hits": self.myvariant_hits}
        if "vep/human/hgvs/" in url:
            return self.vep_response
        raise AssertionError(f"unexpected URL in fake client: {url}")


def _record(protein: str, coding: str, variant_id: int):
    return {
        "_id": f"chr17:g.7675088{protein[-3:]}",
        "_score": 10.0,
        "clinvar": {
            "gene": {"symbol": "TP53"},
            "variant_id": variant_id,
            "hgvs": {
                "protein": [protein],
                "coding": [coding],
            },
            "hg38": {"start": 7675088, "end": 7675088},
            "chrom": "17", "ref": "C", "alt": "T",
            "rcv": [{"accession": "RCV1", "clinical_significance": "Pathogenic",
                     "review_status": "reviewed by expert panel", "origin": "germline"}],
        },
    }


def test_real_rsid_ambiguity_regression_is_refused():
    fake = FakeClient(
        variant_response=[
            {"_id": "chr17:g.7578406C>G"},  # no ClinVar block, like the real ambiguous rsID
            _record("P04637:p.Arg175His", "NM_000546.6:c.524G>A", 12374),
            _record("P04637:p.Arg175Leu", "NM_000546.6:c.524G>T", 182963),
        ]
    )
    with pytest.raises(AmbiguousVariantError) as excinfo:
        VariantResolver(fake).resolve_rsid("rs28934578")
    assert "2 个不同" in str(excinfo.value)
    assert len(excinfo.value.candidates) == 2
    assert "TP53 p.Arg175His" in excinfo.value.candidates
    assert "TP53 p.Arg175Leu" in excinfo.value.candidates


def test_rsid_with_one_canonical_candidate_resolves():
    fake = FakeClient(
        variant_response=[_record("P04637:p.Arg175His", "NM_000546.6:c.524G>A", 12374)]
    )
    query = VariantResolver(fake).resolve_rsid("rs28934578")
    assert (query.gene, query.wt_aa, query.pos, query.mut_aa) == ("TP53", "R", 175, "H")
    assert query.hgvs_c == "NM_000546.6:c.524G>A"
    assert query.rsid == "rs28934578"


def test_other_isoform_only_protein_annotation_is_not_accepted():
    fake = FakeClient(variant_response=[_record("NP_000537.3:p.Arg136His", "NM_000546.6:c.407G>A", 1)])
    with pytest.raises(VariantResolutionError):
        VariantResolver(fake).resolve_rsid("rs123")


def test_transcript_hgvs_selects_mane_and_checks_canonical_wt():
    vep = [{
        "assembly_name": "GRCh38",
        "input": "NM_000546.6:c.524G>A",
        "most_severe_consequence": "missense_variant",
        "transcript_consequences": [
            {"transcript_id": "ENST00000359597", "gene_symbol": "TP53", "protein_start": 175,
             "protein_end": 175, "amino_acids": "R/H", "consequence_terms": ["missense_variant"]},
            {"transcript_id": "ENST00000269305", "gene_symbol": "TP53", "protein_start": 175,
             "protein_end": 175, "amino_acids": "R/H", "consequence_terms": ["missense_variant"],
             "mane_select": "NM_000546.6"},
        ],
    }]
    fake = FakeClient(vep_response=vep)
    query = VariantResolver(fake).resolve_transcript_hgvs("NM_000546.6:c.524G>A")
    assert (query.gene, query.wt_aa, query.pos, query.mut_aa) == ("TP53", "R", 175, "H")
    assert query.transcript_id == "NM_000546.6"
    assert query.hgvs_c == "NM_000546.6:c.524G>A"
    vep_call = next(url for url, _ in fake.calls if "vep/human/hgvs/" in url)
    assert "NM_000546.6%3Ac.524G%3EA" in vep_call


def test_transcript_without_mane_or_with_synonymous_change_is_rejected():
    base = {
        "assembly_name": "GRCh38", "input": "NM_1:c.1A>G",
        "transcript_consequences": [{"gene_symbol": "TP53", "protein_start": 175, "amino_acids": "R/H",
                                     "consequence_terms": ["missense_variant"]}],
    }
    with pytest.raises(VariantResolutionError, match="MANE"):
        VariantResolver(FakeClient(vep_response=[base])).resolve_transcript_hgvs("NM_1:c.1A>G")
    base2 = {
        "assembly_name": "GRCh38", "input": "NM_1:c.1A>G",
        "transcript_consequences": [{"gene_symbol": "TP53", "protein_start": 175, "amino_acids": "R/H",
                                     "consequence_terms": ["synonymous_variant"], "mane_select": "NM_1"}],
    }
    with pytest.raises(Exception, match="不是可结构建模的错义变异"):
        VariantResolver(FakeClient(vep_response=[base2])).resolve_transcript_hgvs("NM_1:c.1A>G")


def test_protein_marker_selection_requires_exact_canonical_marker():
    query = MutationQuery(gene="TP53", wt_aa="R", pos=175, mut_aa="H")
    hits = [
        {"_score": 9, "clinvar": {"hgvs": {"protein": ["NP_000537.3:p.Arg136His"]}}},
        _record("P04637:p.Arg175His", "NM_000546.6:c.524G>A", 12374),
    ]
    chosen = VariantResolver._choose_protein_record(hits, query, "P04637")
    assert chosen is hits[1]


def test_unannotated_protein_is_returned_as_no_clinvar_not_as_benign():
    fake = FakeClient(myvariant_hits=[])
    resolver = VariantResolver(fake)
    query = MutationQuery(gene="TP53", wt_aa="R", pos=175, mut_aa="H")
    metadata = resolver.retrieve(query)
    assert metadata.clinvar_significance is None
    assert metadata.uniprot_id == "P04637"
    assert metadata.canonical_seq[174] == "R"
    assert any("不等于良性" in w for w in metadata.retrieval_warnings)


def test_canonical_wild_type_mismatch_is_rejected_before_structure():
    fake = FakeClient(myvariant_hits=[])
    resolver = VariantResolver(fake)
    wrong = MutationQuery(gene="TP53", wt_aa="Q", pos=175, mut_aa="H")
    with pytest.raises(VariantResolutionError, match="野生型不一致"):
        resolver.retrieve(wrong)


def test_review_stars_mapping():
    assert review_stars("practice guideline") == 4
    assert review_stars("reviewed by expert panel") == 3
    assert review_stars("criteria provided, multiple submitters, no conflicts") == 2
    assert review_stars("criteria provided, single submitter") == 1
    assert review_stars("no assertion criteria provided") == 0
    assert review_stars(None) is None
    assert review_stars("something new") == 0


def _response(status: int, body: bytes = b'{"ok": true}') -> requests.Response:
    response = requests.Response()
    response.status_code = status
    response._content = body
    response.headers = {}
    response.url = "https://example.test/api"
    return response


def test_cached_client_retries_transient_and_does_not_retry_400(monkeypatch, tmp_path):
    monkeypatch.setattr("vus_analyzer.retrieval.client.time.sleep", lambda _: None)
    client = CachedAPIClient(
        cache_dir=tmp_path / "cache", cache_enabled=False, max_attempts=3,
        min_interval_overrides={"example.test": 0.0},
    )
    client.session.headers["User-Agent"] = "test"
    attempts = {"n": 0}

    def flaky_get(*args, **kwargs):
        attempts["n"] += 1
        return _response(503) if attempts["n"] < 3 else _response(200)

    monkeypatch.setattr(client.session, "get", flaky_get)
    assert client.get_json("https://example.test/api") == {"ok": True}
    assert attempts["n"] == 3

    attempts["n"] = 0

    def bad_request(*args, **kwargs):
        attempts["n"] += 1
        return _response(400, b"bad request")

    monkeypatch.setattr(client.session, "get", bad_request)
    with pytest.raises(RetrievalError, match="HTTP 400"):
        client.get_json("https://example.test/api")
    assert attempts["n"] == 1


def test_download_file_is_atomic_and_reuses_existing(tmp_path):
    client = CachedAPIClient(cache_dir=tmp_path / "cache", cache_enabled=False,
                             min_interval_overrides={"example.test": 0.0})
    calls = {"n": 0}
    original = client.session.get

    def fake_get(*args, **kwargs):
        calls["n"] += 1
        return _response(200, b"x" * 100)

    client.session.get = fake_get
    target = tmp_path / "model.cif"
    assert client.download_file("https://example.test/model.cif", target, min_bytes=10) == target
    assert target.read_bytes() == b"x" * 100
    assert calls["n"] == 1
    client.download_file("https://example.test/model.cif", target, min_bytes=10)
    assert calls["n"] == 1
    assert not list(tmp_path.glob("*.part"))
