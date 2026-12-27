from __future__ import annotations

from pathlib import Path

import pytest

from conftest import write_ca_pdb
from vus_analyzer.errors import StructureFetchError
from vus_analyzer.mapping.pdb import PDBModel, PdbFetcher
from vus_analyzer.pipeline import MDMode, PipelineOptions, VUSPipeline
from vus_analyzer.schemas import MutationQuery, VariantMetadata


class FakePdbClient:
    def __init__(self, meta=None, sifts=None, cif="data_2OCJ\nATOM\n"):
        self.meta = meta
        self.sifts = sifts
        self.cif = cif
        self.downloads = []

    def get_json(self, url, timeout=None):
        if "data.rcsb.org" in url:
            return self.meta
        if "pdbe/api/mappings" in url:
            return self.sifts
        raise AssertionError(url)

    def download_file(self, url, dest, timeout=120, min_bytes=1):
        self.downloads.append(url)
        Path(dest).parent.mkdir(parents=True, exist_ok=True)
        Path(dest).write_text(self.cif, encoding="utf-8")
        return Path(dest)


def _meta():
    return {
        "struct": {"title": "Human p53 core domain in the absence of DNA"},
        "rcsb_entry_info": {
            "resolution_combined": [2.05], "experimental_method": "X-ray",
        },
        "rcsb_accession_info": {
            "revision_date": "2023-08-30T00:00:00.000+00:00",
            "major_revision": 1, "minor_revision": 4,
        },
    }


def _sifts(uniprot="P04637", chain="A"):
    return {
        "2ocj": {
            "UniProt": {
                uniprot: {
                    "mappings": [{
                        "chain_id": chain, "entity_id": 1, "unp_start": 94, "unp_end": 312,
                        "identity": 1.0, "coverage": 0.557,
                    }]
                }
            }
        }
    }


def test_pdb_fetcher_calls_rcsb_and_sifts_and_versions_coordinates(tmp_path):
    client = FakePdbClient(_meta(), _sifts())
    model = PdbFetcher(client, tmp_path).fetch("2ocj", "P04637")
    assert model.pdb_id == "2OCJ"
    assert model.title.startswith("Human p53 core domain")
    assert model.method == "X-ray"
    assert model.resolution_angstrom == 2.05
    assert model.revision_date == "2023-08-30"
    assert model.cif_path.name == "PDB-2OCJ-rev1.4.cif"
    assert model.cif_path.read_text(encoding="utf-8").startswith("data_")
    assert model.sifts_path.is_file()
    assert len(model.mappings) == 1 and model.mappings[0]["chain_id"] == "A"
    assert len(client.downloads) == 1 and "2OCJ.cif" in client.downloads[0]


def test_pdb_fetcher_rejects_mapping_absent_and_invalid_id(tmp_path):
    with pytest.raises(StructureFetchError, match="没有 UniProt"):
        PdbFetcher(FakePdbClient(_meta(), _sifts(uniprot="P00000")), tmp_path).fetch("2OCJ", "P04637")
    with pytest.raises(StructureFetchError, match="4 位"):
        PdbFetcher(FakePdbClient(_meta(), _sifts()), tmp_path).fetch("bad-id", "P04637")


def test_pdb_fetcher_rejects_non_cif_download(tmp_path):
    client = FakePdbClient(_meta(), _sifts(), cif="not a cif")
    with pytest.raises(StructureFetchError, match="格式异常"):
        PdbFetcher(client, tmp_path).fetch("2OCJ", "P04637")


def test_crosscheck_maps_through_alignment_and_wt_breaker(tmp_path):
    pdb = write_ca_pdb(tmp_path / "tiny_pdb.pdb", "ACDEFGHIKLMN", list(range(101, 113)))
    query = MutationQuery(gene="TEST", wt_aa="F", pos=5, mut_aa="Y")
    metadata = VariantMetadata(query=query, uniprot_id="P00000", canonical_seq="ACDEFGHIKLMN")
    model = PDBModel(
        pdb_id="1TST", uniprot_id="P00000", cif_path=pdb, sifts_path=tmp_path / "s.json",
        title="test crystal", method="X-ray", resolution_angstrom=1.8, revision_date="2026-01-01",
        source_url="https://www.rcsb.org/structure/1TST",
        sifts_url="https://www.ebi.ac.uk/pdbe/api/mappings/uniprot/1tst",
        mappings=[{"chain_id": "A", "unp_start": 1, "unp_end": 12, "identity": 1.0, "coverage": 1.0}],
    )
    pipeline = VUSPipeline(PipelineOptions(work_dir=tmp_path / "work", weights_yaml=None, md_mode=MDMode.NONE))
    check = pipeline._crosscheck_pdb(metadata, model)
    assert check.pdb_id == "1TST"
    assert check.chain_id == "A"
    assert check.mapped_res_seq == 105
    assert check.wt_aa_in_structure == "F"
    assert check.alignment_identity == 1.0
    assert check.alignment_coverage == 1.0
    assert check.sifts_uniprot_start == 1 and check.sifts_uniprot_end == 12
    assert any("不参与 pLDDT" in n for n in check.notes)

    # Wrong wild type in the experimental structure must stop the cross-check.
    wrong = metadata.model_copy(
        update={
            "query": MutationQuery(gene="TEST", wt_aa="W", pos=5, mut_aa="Y"),
            "canonical_seq": "ACDEWGHIKLMN",
        }
    )
    from vus_analyzer.errors import MappingError
    with pytest.raises(MappingError, match="未通过|熔断"):
        pipeline._crosscheck_pdb(wrong, model)
