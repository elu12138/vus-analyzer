from __future__ import annotations

import pytest

from vus_analyzer.errors import VariantInputError
from vus_analyzer.parsing import parse_gene_mutation, parse_protein_hgvs, parse_variant_spec
from vus_analyzer.schemas import MutationQuery


@pytest.mark.parametrize(
    "text, expected",
    [
        ("R175H", ("R", 175, "H")),
        ("p.R175H", ("R", 175, "H")),
        ("p.Arg175His", ("R", 175, "H")),
        ("Arg175His", ("R", 175, "H")),
        ("p.arg175his", ("R", 175, "H")),
    ],
)
def test_parse_protein_hgvs_formats(text, expected):
    assert parse_protein_hgvs(text) == expected


@pytest.mark.parametrize("text", ["R175R", "p.Arg175Arg", "X175H", "p.Arg0His", "p.Ter175His", "R175*", ""])
def test_invalid_or_nonsynonymous_input_is_rejected(text):
    with pytest.raises(VariantInputError):
        parse_protein_hgvs(text)


def test_query_properties_are_canonical_hgvs():
    query = parse_gene_mutation("tp53", "p.Arg175His")
    assert query.gene == "TP53"
    assert query.protein_hgvs == "p.Arg175His"
    assert query.protein_change_1 == "R175H"
    assert query.label == "TP53 p.Arg175His"
    assert query.tag == "TP53_R175H"


@pytest.mark.parametrize(
    "spec, expected",
    [
        ("rs28934578", "rs28934578"),
        ("NM_000546.6:c.524G>A", "NM_000546.6:c.524G>A"),
        ("TP53 R175H", "TP53_R175H"),
        ("TP53:p.Arg175His", "TP53_R175H"),
    ],
)
def test_parse_variant_spec(spec, expected):
    result = parse_variant_spec(spec)
    if isinstance(result, MutationQuery):
        assert result.tag == expected
    else:
        assert result == expected


@pytest.mark.parametrize("spec", ["", "TP53", "A B C", "not a variant", "rs"])
def test_unparseable_specs(spec):
    with pytest.raises(VariantInputError):
        parse_variant_spec(spec)

