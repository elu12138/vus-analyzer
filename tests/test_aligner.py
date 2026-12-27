from __future__ import annotations

from pathlib import Path

import pytest

from conftest import write_ca_pdb
from vus_analyzer.errors import MappingError, WildTypeMismatchError
from vus_analyzer.mapping.aligner import StructureMapper
from vus_analyzer.schemas import MutationQuery, VariantMetadata


def _metadata(sequence: str, wt: str, pos: int, mut: str = "Y") -> VariantMetadata:
    return VariantMetadata(
        query=MutationQuery(gene="TEST", wt_aa=wt, pos=pos, mut_aa=mut),
        uniprot_id="P00000",
        canonical_seq=sequence,
    )


def test_offset_numbering_is_mapped_by_sequence_not_by_raw_number(tmp_path, simple_sequence):
    path = write_ca_pdb(tmp_path / "offset.pdb", simple_sequence, list(range(101, 113)))
    mapped = StructureMapper().map_residue(
        _metadata(simple_sequence, "F", 5), path, source_url="https://example.test/model"
    )
    assert mapped.mapped_res_seq == 105
    assert mapped.source_uniprot_pos == 5
    assert mapped.wt_aa_in_structure == "F"
    assert mapped.alignment_identity == 1.0
    assert mapped.alignment_coverage == 1.0
    assert mapped.mapping_method.startswith("global_pairwise")
    assert mapped.source_url == "https://example.test/model"


def test_missing_loop_is_not_silently_mapped(tmp_path, simple_sequence):
    # Canonical E at pos 4 is deleted from the structure; the structure numbering still
    # reflects the canonical offsets.  Pos 4 must be reported as a gap, pos 5 must map.
    gapped_sequence = simple_sequence[:3] + simple_sequence[4:]
    gapped_numbers = [1, 2, 3, 5, 6, 7, 8, 9, 10, 11, 12]
    path = write_ca_pdb(tmp_path / "gapped.pdb", gapped_sequence, gapped_numbers)
    mapper = StructureMapper()
    with pytest.raises(MappingError, match="缺口|缺失"):
        mapper.map_residue(_metadata(simple_sequence, "E", 4), path)
    mapped = mapper.map_residue(_metadata(simple_sequence, "F", 5), path)
    assert mapped.mapped_res_seq == 5
    assert mapped.wt_aa_in_structure == "F"
    assert 0.9 < mapped.alignment_coverage < 1.0
    assert mapped.alignment_identity == 1.0


def test_wild_type_circuit_breaker_stops_on_structure_mismatch(tmp_path):
    canonical = "ACDEFGHIKLMN"
    structure_sequence = "ACDDFGHIKLMN"  # canonical/query E4, structure D4
    path = write_ca_pdb(tmp_path / "mismatch.pdb", structure_sequence, list(range(1, 13)))
    with pytest.raises(WildTypeMismatchError, match="熔断"):
        StructureMapper().map_residue(_metadata(canonical, "E", 4), path)


def test_internal_canonical_inconsistency_stops_before_alignment(tmp_path, simple_sequence):
    path = write_ca_pdb(tmp_path / "tiny.pdb", simple_sequence, list(range(1, 13)))
    with pytest.raises(WildTypeMismatchError, match="内部不一致"):
        StructureMapper().map_residue(_metadata(simple_sequence, "G", 4), path)


def test_out_of_range_position_and_missing_chain(tmp_path, simple_sequence):
    path = write_ca_pdb(tmp_path / "tiny.pdb", simple_sequence, list(range(1, 13)))
    with pytest.raises(MappingError, match="超出"):
        StructureMapper().map_residue(_metadata(simple_sequence, "F", 100), path)
    with pytest.raises(MappingError, match="不存在链"):
        StructureMapper().map_residue(_metadata(simple_sequence, "F", 5), path, chain_id="Z")


def test_unknown_residue_is_treated_as_gap_not_guessed(tmp_path, simple_sequence):
    # Replace canonical D3 with a non-standard hetero residue: D3 is effectively absent.
    pdb = tmp_path / "hetero.pdb"
    lines = []
    for index, letter in enumerate("ACE" + simple_sequence[4:]):
        resnum = index + 1
        resname = "MSE" if resnum == 3 else {
            "A": "ALA", "C": "CYS", "E": "GLU", "F": "PHE", "G": "GLY", "H": "HIS",
            "I": "ILE", "K": "LYS", "L": "LEU", "M": "MET", "N": "ASN",
        }[letter]
        lines.append(
            f"ATOM  {index+1:5d}  CA  {resname:>3s} A{resnum:4d}    "
            f"{index * 3.8:8.3f}{0.0:8.3f}{0.0:8.3f}  1.00 80.00           C"
        )
    lines.append("END")
    pdb.write_text("\n".join(lines) + "\n", encoding="utf-8")
    with pytest.raises(MappingError):
        StructureMapper().map_residue(_metadata(simple_sequence, "D", 3), pdb)

