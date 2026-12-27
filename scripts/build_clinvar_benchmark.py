#!/usr/bin/env python3
"""Build a leakage-aware ClinVar missense benchmark from the official summary table.

Only high-confidence germline missense SNVs with 2+ review stars are retained.
The script streams the gzipped table in chunks, so it does not require loading
the multi-hundred-MB file into memory.

Usage:
    python scripts/build_clinvar_benchmark.py --download
    python scripts/build_clinvar_benchmark.py --clinvar data/clinvar/variant_summary.txt.gz
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import re
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import pandas as pd
import requests

AA3_TO_1 = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C",
    "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H", "Ile": "I",
    "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P",
    "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V",
}
HIGH_CONF_REVIEW = {
    "practice guideline",
    "reviewed by expert panel",
    "criteria provided, multiple submitters, no conflicts",
}
PATHOGENIC_SET = {"Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic"}
BENIGN_SET = {"Benign", "Likely benign", "Benign/Likely benign"}
HGVSP_PATTERN = re.compile(r"\(p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})\)")
VALID_GENE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9.-]*$")
CLINVAR_URL = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz"
DEFAULT_USECOLS = {
    "VariationID", "Type", "Name", "GeneSymbol", "ClinicalSignificance", "ReviewStatus",
    "Assembly", "OriginSimple", "PhenotypeList", "LastEvaluated",
}


def parse_missense(name: Any) -> tuple[str, int, str] | None:
    if not isinstance(name, str):
        return None
    match = HGVSP_PATTERN.search(name)
    if not match:
        return None
    wt3, pos_str, mut3 = match.groups()
    if wt3 not in AA3_TO_1 or mut3 not in AA3_TO_1:
        return None
    wt1, mut1, pos = AA3_TO_1[wt3], AA3_TO_1[mut3], int(pos_str)
    if wt1 == mut1 or pos < 2:  # ignore synonymous and initiator-codon changes
        return None
    return wt1, pos, mut1


def download_summary(dest: Path, url: str = CLINVAR_URL) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    temp = dest.with_suffix(dest.suffix + ".part")
    with requests.get(url, stream=True, timeout=(30, 180)) as response:
        response.raise_for_status()
        total = int(response.headers.get("Content-Length") or 0)
        done = 0
        last_report = 0
        with temp.open("wb") as handle:
            for chunk in response.iter_content(chunk_size=1024 * 1024):
                if not chunk:
                    continue
                handle.write(chunk)
                done += len(chunk)
                if done - last_report > 50 * 1024 * 1024:
                    print(f"downloaded {done / 1e6:.0f} MB" + (f" / {total / 1e6:.0f} MB" if total else ""), flush=True)
                    last_report = done
    temp.replace(dest)
    print(f"ClinVar summary saved: {dest} ({dest.stat().st_size / 1e6:.0f} MB)")


def sha256_file(path: Path, max_bytes: int = 128 * 1024 * 1024) -> str:
    """Hash the first/last chunks for large files, or the full file if small."""
    size = path.stat().st_size
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        if size <= max_bytes:
            for chunk in iter(lambda: handle.read(1024 * 1024), b""):
                digest.update(chunk)
            return digest.hexdigest()
        digest.update(handle.read(max_bytes // 2))
        handle.seek(-(max_bytes // 2), 2)
        digest.update(handle.read(max_bytes // 2))
    return digest.hexdigest()


def build_benchmark(
    clinvar_gz: Path,
    out_csv: Path,
    *,
    max_per_gene_per_class: int = 15,
    total_per_class: int = 500,
    seed: int = 42,
    chunksize: int = 200_000,
    include_somatic: bool = False,
    meta_json: Path | None = None,
) -> pd.DataFrame:
    clinvar_gz = Path(clinvar_gz)
    if not clinvar_gz.is_file():
        raise FileNotFoundError(f"ClinVar 汇总表不存在: {clinvar_gz}")
    chunks: list[pd.DataFrame] = []
    total_rows = 0
    missing_columns: set[str] = DEFAULT_USECOLS.copy()
    for chunk in pd.read_csv(
        clinvar_gz,
        sep="\t",
        compression="infer",
        chunksize=chunksize,
        low_memory=False,
        dtype={"GeneSymbol": "string", "ReviewStatus": "string", "ClinicalSignificance": "string", "Type": "string", "Assembly": "string", "OriginSimple": "string", "Name": "string"},
        usecols=lambda column: column.lstrip("#") in DEFAULT_USECOLS,
    ):
        chunk.columns = [str(c).lstrip("#") for c in chunk.columns]
        total_rows += len(chunk)
        missing_columns -= set(chunk.columns)
        if missing_columns:
            continue
        review = chunk["ReviewStatus"].fillna("").str.strip().str.lower()
        significance = chunk["ClinicalSignificance"].fillna("").str.strip()
        type_ok = chunk["Type"].fillna("").eq("single nucleotide variant")
        assembly_ok = chunk["Assembly"].fillna("").eq("GRCh38")
        origin_ok = (
            chunk["OriginSimple"].fillna("").str.lower().str.contains("germline")
            if not include_somatic
            else pd.Series(True, index=chunk.index)
        )
        genes = chunk["GeneSymbol"].fillna("").astype(str).str.strip()
        gene_ok = genes.str.match(VALID_GENE) & ~genes.str.contains(";", regex=False)
        curated = chunk[
            assembly_ok & type_ok & origin_ok & gene_ok
            & review.isin(HIGH_CONF_REVIEW)
            & significance.isin(PATHOGENIC_SET | BENIGN_SET)
        ].copy()
        if curated.empty:
            continue
        curated["GeneSymbol"] = genes.loc[curated.index]
        curated["ReviewStatus"] = review.loc[curated.index]
        curated["ClinicalSignificance"] = significance.loc[curated.index]
        curated["OriginSimple"] = chunk["OriginSimple"].fillna("").loc[curated.index]
        curated = curated.drop(columns=["Assembly", "Type"], errors="ignore")
        parsed = curated["Name"].map(parse_missense)
        curated = curated[parsed.notna()].copy()
        parsed_valid = parsed[parsed.notna()]
        if curated.empty:
            continue
        curated[["wt_aa", "pos", "mut_aa"]] = pd.DataFrame(parsed_valid.tolist(), index=curated.index)
        curated["label"] = curated["ClinicalSignificance"].isin(PATHOGENIC_SET).astype(int)
        chunks.append(curated)

    if missing_columns:
        raise ValueError(f"ClinVar summary 缺少必要列: {sorted(missing_columns)}")
    if not chunks:
        raise ValueError("未筛选出任何符合条件的记录；请检查 ClinVar 文件版本和筛选条件")

    df = pd.concat(chunks, ignore_index=True)
    # A protein change may occur on several nucleotide records.  If both pathogenic
    # and benign labels exist for the same protein-level event, drop it rather than
    # choosing a label arbitrarily.
    key = ["GeneSymbol", "wt_aa", "pos", "mut_aa"]
    label_counts = df.groupby(key, dropna=False)["label"].nunique()
    conflicting = set(label_counts[label_counts > 1].index)
    if conflicting:
        multi = pd.Series(
            [tuple(index) in conflicting for index in df[key].itertuples(index=False, name=None)],
            index=df.index,
        )
        print(f"dropping {int(multi.sum())} rows with conflicting labels for the same protein change")
        df = df.loc[~multi].copy()
    df = df.drop_duplicates(subset=key, keep="first").reset_index(drop=True)

    # Cap each gene/class cell before balancing.  This avoids BRCA1/2/TP53 dominating
    # the calibration set.  Keep the random seed recorded in the sidecar metadata.
    sampled_parts: list[pd.DataFrame] = []
    for _, group in df.groupby(["GeneSymbol", "label"], sort=True, group_keys=False):
        n = min(len(group), int(max_per_gene_per_class))
        sampled_parts.append(group.sample(n=n, random_state=seed))
    capped = pd.concat(sampled_parts, ignore_index=True)

    pos_df = capped[capped["label"] == 1]
    neg_df = capped[capped["label"] == 0]
    n_sample = min(len(pos_df), len(neg_df), int(total_per_class))
    if n_sample < 10:
        raise ValueError(
            f"可用样本过少（致病={len(pos_df)}, 良性={len(neg_df)}）；不能建立有意义的校准集"
        )
    bench = pd.concat(
        [
            pos_df.sample(n=n_sample, random_state=seed),
            neg_df.sample(n=n_sample, random_state=seed),
        ],
        ignore_index=True,
    ).rename(columns={"GeneSymbol": "gene"})
    bench["label"] = bench["label"].astype(int)
    bench = bench.sample(frac=1.0, random_state=seed).reset_index(drop=True)
    out_cols = [
        "VariationID", "gene", "wt_aa", "pos", "mut_aa", "label",
        "ClinicalSignificance", "ReviewStatus", "OriginSimple", "PhenotypeList",
    ]
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    temp_csv = out_csv.with_suffix(out_csv.suffix + ".part")
    bench[out_cols].to_csv(temp_csv, index=False)
    temp_csv.replace(out_csv)

    stats: dict[str, Any] = {
        "created_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "source": str(clinvar_gz),
        "source_size_bytes": clinvar_gz.stat().st_size,
        "source_partial_sha256": sha256_file(clinvar_gz),
        "rows_scanned": int(total_rows),
        "output_csv": str(out_csv),
        "rows_output": int(len(bench)),
        "pathogenic": int(n_sample),
        "benign": int(n_sample),
        "unique_genes": int(bench["gene"].nunique()),
        "genes_with_both_classes": int(
            (bench.groupby("gene")["label"].nunique() == 2).sum()
        ),
        "max_per_gene_per_class": int(max_per_gene_per_class),
        "total_per_class_requested": int(total_per_class),
        "random_seed": int(seed),
        "include_somatic": bool(include_somatic),
        "filters": {
            "assembly": "GRCh38",
            "type": "single nucleotide variant",
            "review_status": sorted(HIGH_CONF_REVIEW),
            "pathogenic_significance": sorted(PATHOGENIC_SET),
            "benign_significance": sorted(BENIGN_SET),
            "germline_only": not include_somatic,
            "protein_level_conflicts_dropped": len(conflicting),
        },
    }
    if meta_json is None:
        meta_json = out_csv.with_name(out_csv.stem + "_metadata.json")
    meta_json.parent.mkdir(parents=True, exist_ok=True)
    meta_json.write_text(json.dumps(stats, ensure_ascii=False, indent=2), encoding="utf-8")
    print(
        f"筛选完成：{len(bench)} 条错义突变（致病={n_sample}, 良性={n_sample}），"
        f"覆盖 {bench['gene'].nunique()} 个独立基因 -> {out_csv}"
    )
    print(f"数据集元信息 -> {meta_json}")
    return bench


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--clinvar", type=Path, default=Path("data/clinvar/variant_summary.txt.gz"))
    parser.add_argument("--out", type=Path, default=Path("data/benchmark/clinvar_missense_bench.csv"))
    parser.add_argument("--download", action="store_true", help="若本地汇总表不存在则从 NCBI FTP 下载")
    parser.add_argument("--force-download", action="store_true", help="即使本地文件存在也重新下载")
    parser.add_argument("--max-per-gene-per-class", type=int, default=15)
    parser.add_argument("--total-per-class", type=int, default=500)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--include-somatic", action="store_true", help="不推荐：会引入肿瘤体细胞热点")
    args = parser.parse_args(argv)
    try:
        if args.force_download or (args.download and not args.clinvar.is_file()):
            download_summary(args.clinvar)
        if not args.clinvar.is_file():
            raise FileNotFoundError(
                f"ClinVar 汇总表不存在: {args.clinvar}；请加 --download 或手动提供文件"
            )
        build_benchmark(
            args.clinvar,
            args.out,
            max_per_gene_per_class=args.max_per_gene_per_class,
            total_per_class=args.total_per_class,
            seed=args.seed,
            include_somatic=args.include_somatic,
        )
    except Exception as exc:
        print(f"ERROR: {type(exc).__name__}: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
