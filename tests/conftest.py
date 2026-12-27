from __future__ import annotations

from pathlib import Path

import pytest

from vus_analyzer.config import ThresholdConfig, load_thresholds
from vus_analyzer.schemas import AA1_TO_3, MappedStructure, MutationQuery, VariantMetadata


@pytest.fixture(scope="session")
def project_root() -> Path:
    return Path(__file__).resolve().parents[1]


@pytest.fixture(scope="session")
def cfg() -> ThresholdConfig:
    return load_thresholds()


def write_ca_pdb(path: Path, sequence: str, resnums: list[int], chain: str = "A") -> Path:
    lines = []
    serial = 1
    for index, (letter, resnum) in enumerate(zip(sequence, resnums)):
        resname = AA1_TO_3[letter].upper()
        x = float(index * 3.8)
        lines.append(
            f"ATOM  {serial:5d}  CA  {resname:>3s} {chain}{resnum:4d}    "
            f"{x:8.3f}{0.0:8.3f}{0.0:8.3f}{1.0:6.2f}{80.0:6.2f}           C"
        )
        serial += 1
    lines.append("END")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


@pytest.fixture
def simple_sequence() -> str:
    return "ACDEFGHIKLMN"


@pytest.fixture
def simple_metadata(simple_sequence: str) -> VariantMetadata:
    query = MutationQuery(gene="TEST", wt_aa="F", pos=5, mut_aa="Y")
    return VariantMetadata(
        query=query,
        uniprot_id="P00000",
        canonical_seq=simple_sequence,
        entry_name="TEST_HUMAN",
        protein_name="Synthetic test protein",
        functional_sites=[],
    )


@pytest.fixture
def tiny_wt(tmp_path: Path, simple_sequence: str) -> Path:
    return write_ca_pdb(tmp_path / "tiny_wt.pdb", simple_sequence, list(range(1, 13)))


@pytest.fixture
def tiny_mapped(tmp_path: Path, simple_sequence: str) -> MappedStructure:
    path = write_ca_pdb(tmp_path / "tiny_mapped.pdb", simple_sequence, list(range(1, 13)))
    return MappedStructure(
        source="AlphaFoldDB",
        structure_path=path,
        pae_path=None,
        chain_id="A",
        mapped_res_seq=5,
        source_uniprot_pos=5,
        wt_aa_in_canonical="F",
        wt_aa_in_structure="F",
        alignment_identity=1.0,
        alignment_coverage=1.0,
        mapping_method="test_global_alignment",
        structure_version="test-v1",
        plddt_available=True,
    )


def make_atom(name: str, coord: tuple[float, float, float], element: str, bfactor: float = 80.0):
    from Bio.PDB.Atom import Atom
    import numpy as np

    return Atom(name, np.asarray(coord, dtype=float), bfactor, 1.0, " ", name, 1, element)


def make_residue(resname: str, seq: int, atoms: list[tuple[str, tuple[float, float, float], str]]):
    from Bio.PDB.Residue import Residue

    residue = Residue((" ", seq, " "), resname, " ")
    for index, (name, coord, element) in enumerate(atoms):
        atom = make_atom(name, coord, element)
        atom.set_serial_number(index + 1)
        residue.add(atom)
    return residue


def make_chain(residues: list):
    from Bio.PDB.Chain import Chain
    from Bio.PDB.Model import Model
    from Bio.PDB.Structure import Structure

    structure = Structure("test")
    model = Model(0)
    structure.add(model)
    chain = Chain("A")
    model.add(chain)
    for residue in residues:
        chain.add(residue)
    return structure, chain
