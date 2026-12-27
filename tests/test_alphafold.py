from __future__ import annotations

from pathlib import Path

import pytest

from vus_analyzer.errors import StructureFetchError
from vus_analyzer.mapping.alphafold import AlphaFoldFetcher


class FakeClient:
    def __init__(self, payload, cif="data_test\nATOM\n", pae='[{"predicted_aligned_error": [[1]]}]'):
        self.payload = payload
        self.cif = cif
        self.pae = pae
        self.downloads = []

    def get_json(self, url, timeout=None):
        return self.payload

    def download_file(self, url, dest, min_bytes=1, timeout=180):
        self.downloads.append((url, Path(dest)))
        Path(dest).parent.mkdir(parents=True, exist_ok=True)
        Path(dest).write_text(self.pae if "pae" in url else self.cif, encoding="utf-8")
        return Path(dest)


def _entry(entry_id, start, end, version=6):
    return {
        "entryId": entry_id, "uniprotAccession": "P00000", "uniprotStart": start,
        "uniprotEnd": end, "latestVersion": version,
        "cifUrl": f"https://example.test/{entry_id}.cif",
        "paeDocUrl": f"https://example.test/{entry_id}-pae.json",
        "toolUsed": "AlphaFold test",
    }


def test_selects_fragment_covering_target_pos(tmp_path):
    client = FakeClient([_entry("AF-P1", 1, 200), _entry("AF-P2", 201, 400)])
    model = AlphaFoldFetcher(client, tmp_path).fetch("P00000", target_pos=333, expected_length=400)
    assert model.entry_id == "AF-P2"
    assert model.cif_path.name == "AF-P2-model_v6.cif"
    assert model.cif_path.read_text(encoding="utf-8") == client.cif
    assert model.pae_path is not None and model.pae_path.exists()
    assert model.model_range == (201, 400)


def test_no_entry_covering_target_is_clear_error(tmp_path):
    client = FakeClient([_entry("AF-P1", 1, 100)])
    with pytest.raises(StructureFetchError, match="没有覆盖残基"):
        AlphaFoldFetcher(client, tmp_path).fetch("P00000", target_pos=250)


def test_empty_metadata_and_invalid_cif_are_errors(tmp_path):
    with pytest.raises(StructureFetchError, match="未收录"):
        AlphaFoldFetcher(FakeClient([]), tmp_path).fetch("P00000")
    client = FakeClient([_entry("AF-P1", 1, 100)], cif="not a cif")
    with pytest.raises(StructureFetchError, match="格式异常"):
        AlphaFoldFetcher(client, tmp_path).fetch("P00000", target_pos=50)


def test_versioned_filenames_avoid_serving_old_model(tmp_path):
    client = FakeClient([_entry("AF-P1", 1, 100, version=6)])
    fetcher = AlphaFoldFetcher(client, tmp_path)
    first = fetcher.fetch("P00000", target_pos=50)
    client.payload = [_entry("AF-P1", 1, 100, version=7)]
    second = fetcher.fetch("P00000", target_pos=50)
    assert first.cif_path.name != second.cif_path.name
    assert "v7" in second.cif_path.name
