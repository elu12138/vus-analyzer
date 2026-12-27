from __future__ import annotations

from pathlib import Path

import pytest

from conftest import make_chain, make_residue
from vus_analyzer.config import GeometryThresholds
from vus_analyzer.errors import MutagenesisError
from vus_analyzer.features.static_geom import StaticFeatureExtractor
from vus_analyzer.schemas import MutationQuery


def _extractor() -> StaticFeatureExtractor:
    return StaticFeatureExtractor(GeometryThresholds())


def test_adjacent_backbone_pairs_are_not_false_clashes():
    target = make_residue(
        "ARG", 2, [("CA", (0.0, 0.0, 0.0), "C"), ("C", (1.2, 0.0, 0.0), "C")]
    )
    previous = make_residue("ALA", 1, [("C", (-1.3, 0.0, 0.0), "C"), ("CA", (-2.4, 0.0, 0.0), "C")])
    following = make_residue("GLY", 3, [("N", (2.4, 0.0, 0.0), "N"), ("CA", (3.3, 0.0, 0.0), "C")])
    _, chain = make_chain([previous, target, following])
    count, max_overlap, details = _extractor()._steric_env(chain, target, collect_details=True)
    assert count == 0
    assert max_overlap == 0.0
    assert details == []


def test_nonbonded_sidechain_overlap_is_counted_and_detailed():
    target = make_residue(
        "ARG", 10,
        [("CA", (0.0, 0.0, 0.0), "C"), ("CB", (0.0, 0.0, 1.0), "C")],
    )
    clash_partner = make_residue(
        "LEU", 20,
        [("CA", (20.0, 0.0, 0.0), "C"), ("CB", (0.0, 0.0, 3.9), "C")],
    )
    _, chain = make_chain([target, clash_partner])
    count, max_overlap, details = _extractor()._steric_env(chain, target, collect_details=True)
    assert count == 1
    assert max_overlap == pytest.approx(0.5, abs=0.001)
    assert len(details) == 1
    detail = details[0]
    assert detail.target_atom == "CB"
    assert detail.neighbor_res_name == "LEU"
    assert detail.neighbor_res_seq == 20
    assert detail.overlap == pytest.approx(0.5, abs=0.001)
    assert len(detail.coord_target) == 3


def test_native_disulfide_is_not_a_clash():
    target = make_residue("CYS", 10, [("SG", (10.0, 10.0, 10.0), "S")])
    partner = make_residue("CYS", 30, [("SG", (12.0, 10.0, 10.0), "S")])
    _, chain = make_chain([target, partner])
    count, max_overlap, _ = _extractor()._steric_env(chain, target, collect_details=False)
    assert count == 0
    assert max_overlap == 0.0


def test_hbond_requires_donor_hydrogen_geometry_and_can_differ_between_states():
    # D–H–A angle ≈ 126.9°, D–A distance 3.2 Å.  Target SER is the donor.
    target = make_residue(
        "SER", 5,
        [("OG", (0.0, 0.0, 0.0), "O"), ("HG", (1.0, 0.0, 0.0), "H")],
    )
    acceptor = make_residue("ASP", 9, [("OD1", (2.5, 2.0, 0.0), "O")])
    _, chain = make_chain([target, acceptor])
    pairs, geometry_valid = _extractor()._hbond_pairs(chain, target)
    assert geometry_valid is True
    assert len(pairs) == 1
    distance, label = next(iter(pairs.values()))
    assert distance == pytest.approx(3.2, abs=0.01)
    assert "SER5:OG" in label and "ASP9:OD1" in label

    # Without explicit hydrogens the same heavy-atom proximity is only a proxy.
    no_h_target = make_residue("SER", 5, [("OG", (0.0, 0.0, 0.0), "O")])
    _, no_h_chain = make_chain([no_h_target, make_residue("ASP", 9, [("OD1", (2.5, 2.0, 0.0), "O")])])
    proxy_pairs, geometry_valid2 = _extractor()._hbond_pairs(no_h_chain, no_h_target)
    assert geometry_valid2 is False
    assert len(proxy_pairs) == 1

    # Wrong angle: move the hydrogen to the opposite direction, no H-bond.
    bad_target = make_residue(
        "SER", 5,
        [("OG", (0.0, 0.0, 0.0), "O"), ("HG", (-1.0, 0.0, 0.0), "H")],
    )
    _, bad_chain = make_chain([bad_target, make_residue("ASP", 9, [("OD1", (2.5, 2.0, 0.0), "O")])])
    bad_pairs, geometry_valid3 = _extractor()._hbond_pairs(bad_chain, bad_target)
    assert geometry_valid3 is True
    assert bad_pairs == {}


def test_salt_bridge_counts_oppositely_charged_partners_only():
    target = make_residue("ARG", 5, [("NH1", (0.0, 0.0, 0.0), "N"), ("NH2", (1.0, 0.0, 0.0), "N")])
    asp = make_residue("ASP", 9, [("OD1", (3.0, 0.0, 0.0), "O")])
    asp_far = make_residue("GLU", 20, [("OE1", (8.0, 0.0, 0.0), "O")])
    neutral = make_residue("SER", 30, [("OG", (2.0, 0.0, 0.0), "O")])
    _, chain = make_chain([target, asp, asp_far, neutral])
    assert _extractor()._count_salt_bridges(chain, target) == 1
    # Alanine at the target forms no salt bridge.
    ala = make_residue("ALA", 5, [("CB", (0.0, 0.0, 0.0), "C")])
    assert _extractor()._count_salt_bridges(chain, ala) == 0


def test_extract_refuses_to_use_wild_type_as_a_fake_mutant(tiny_mapped):
    query = MutationQuery(gene="TEST", wt_aa="F", pos=5, mut_aa="Y")
    with pytest.raises(MutagenesisError, match="拒绝回退|必须提供"):
        _extractor().extract(tiny_mapped, query, None)
