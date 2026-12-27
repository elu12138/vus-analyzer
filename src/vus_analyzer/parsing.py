"""Variant-notation normalization independent from CLI/web layers."""

from __future__ import annotations

import re

from vus_analyzer.errors import VariantInputError
from vus_analyzer.schemas import AA1_TO_3, AA3_TO_1, STANDARD_AA, MutationQuery

MUT_1_RE = re.compile(r"^(?:p\.)?([A-Za-z])(\d+)([A-Za-z])$")
MUT_3_RE = re.compile(r"^(?:p\.)?([A-Za-z]{3})(\d+)([A-Za-z]{3})$")
RSID_RE = re.compile(r"^rs\d+$", re.IGNORECASE)
TRANSCRIPT_HGVS_RE = re.compile(r"^[A-Za-z0-9_.-]+:c\..+$")


def aa3_to_1(token: str) -> str:
    key = token.strip().upper()
    if key not in AA3_TO_1:
        raise VariantInputError(f"非法三字母氨基酸缩写: {token}")
    return AA3_TO_1[key]


def parse_protein_hgvs(text: str) -> tuple[str, int, str]:
    """Parse p.Arg175His / p.R175H / R175H and return one-letter fields."""
    s = text.strip()
    if m := MUT_3_RE.match(s):
        wt = aa3_to_1(m.group(1))
        mut = aa3_to_1(m.group(3))
        pos = int(m.group(2))
    elif m := MUT_1_RE.match(s):
        wt, pos, mut = m.group(1).upper(), int(m.group(2)), m.group(3).upper()
    else:
        raise VariantInputError(
            f"无法解析蛋白突变 '{text}'；示例: R175H、p.R175H、p.Arg175His"
        )
    if wt not in STANDARD_AA or mut not in STANDARD_AA:
        raise VariantInputError(f"非标准氨基酸或终止密码子不能作为错义突变: {text}")
    if pos < 1:
        raise VariantInputError("氨基酸位置必须为 1-based 正整数")
    if wt == mut:
        raise VariantInputError(f"野生型与突变型氨基酸相同，不是错义突变: {text}")
    return wt, pos, mut


def parse_gene_mutation(gene: str, mutation: str) -> MutationQuery:
    wt, pos, mut = parse_protein_hgvs(mutation)
    return MutationQuery(
        gene=gene,
        wt_aa=wt,
        pos=pos,
        mut_aa=mut,
        hgvs_c=None,
        input_spec=f"{gene.strip()} {mutation.strip()}",
    )


def parse_variant_spec(spec: str) -> MutationQuery | str:
    """Classify a single free-text input.

    Returns a MutationQuery for ``GENE MUTATION`` input, otherwise a normalized
    identifier string (``rs...`` or transcript ``...:c....``) for resolution.
    """
    s = " ".join(spec.strip().split())
    if not s:
        raise VariantInputError("请输入变异，例如 TP53 R175H、rs28934578 或 NM_000546.6:c.524G>A")
    if RSID_RE.match(s):
        return s.lower()
    if TRANSCRIPT_HGVS_RE.match(s):
        return s
    parts = s.replace(":", " ").split(" ", 1)
    if len(parts) == 2:
        return parse_gene_mutation(parts[0], parts[1])
    raise VariantInputError(
        "无法识别输入格式；请使用 'TP53 R175H'、'rs28934578' 或 'NM_000546.6:c.524G>A'"
    )


def hgvs3_from_one(wt: str, mut: str) -> tuple[str, str]:
    return AA1_TO_3[wt], AA1_TO_3[mut]

