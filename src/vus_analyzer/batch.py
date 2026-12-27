"""Batch feature extraction with per-row failure isolation and audit CSV."""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path
from typing import Callable

from vus_analyzer.errors import VusAnalyzerError
from vus_analyzer.pipeline import MDMode, PipelineOptions, VUSPipeline
from vus_analyzer.schemas import MutationQuery

OUTPUT_FIELDS = [
    "gene", "wt_aa", "pos", "mut_aa", "label", "uniprot_id", "structure_source",
    "structure_version", "mapped_res_seq", "plddt_target", "plddt_local_mean",
    "low_confidence_flag", "rsa", "rsa_class", "clash_count", "wt_clash_count",
    "clash_delta", "max_clash_overlap", "hbond_wt_count", "hbond_mut_count",
    "hbond_delta", "hbond_method", "salt_bridge_delta", "ddg_kcal_mol",
    "geometry_relaxed", "mutation_applied", "evidence_tags",
]


@dataclass
class BatchSummary:
    output_csv: Path
    errors_csv: Path
    total: int
    succeeded: int
    skipped: int


def _csv_value(value: object) -> object:
    if value is None:
        return ""
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, list):
        return " | ".join(str(v) for v in value)
    return value


def run_batch(
    input_csv: Path | str,
    output_csv: Path | str,
    *,
    md_mode: MDMode = MDMode.RELAX,
    work_dir: Path | str = Path("data"),
    thresholds_path: Path | str | None = None,
    limit: int | None = None,
    fail_fast: bool = False,
    progress: Callable[[int, int, MutationQuery | None, str], None] | None = None,
) -> BatchSummary:
    input_csv, output_csv = Path(input_csv), Path(output_csv)
    if not input_csv.is_file():
        raise VusAnalyzerError(f"批量输入 CSV 不存在：{input_csv}")
    with input_csv.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        if not reader.fieldnames:
            raise VusAnalyzerError("批量输入 CSV 没有表头")
        required = {"gene", "wt_aa", "pos", "mut_aa"}
        missing = sorted(required - set(reader.fieldnames))
        if missing:
            raise VusAnalyzerError(f"批量输入 CSV 缺少列：{', '.join(missing)}")
        rows = list(reader)
    if limit is not None:
        rows = rows[: max(0, int(limit))]
    output_csv.parent.mkdir(parents=True, exist_ok=True)
    errors_csv = output_csv.with_name(output_csv.stem + "_errors.csv")
    temp_output = output_csv.with_suffix(output_csv.suffix + ".part")
    temp_errors = errors_csv.with_suffix(errors_csv.suffix + ".part")
    options = PipelineOptions(
        work_dir=Path(work_dir),
        thresholds_path=Path(thresholds_path) if thresholds_path else None,
        weights_yaml=None,
        md_mode=md_mode,
        generate_report=False,
        generate_html=False,
    )
    pipeline = VUSPipeline(options)
    succeeded = skipped = 0
    try:
        with (
            temp_output.open("w", encoding="utf-8-sig", newline="") as out_handle,
            temp_errors.open("w", encoding="utf-8-sig", newline="") as err_handle,
        ):
            writer = csv.DictWriter(out_handle, fieldnames=OUTPUT_FIELDS, extrasaction="ignore")
            err_writer = csv.DictWriter(
                err_handle,
                fieldnames=["row_number", "gene", "wt_aa", "pos", "mut_aa", "error_type", "error"],
            )
            writer.writeheader()
            err_writer.writeheader()
            for index, row in enumerate(rows, start=1):
                query: MutationQuery | None = None
                try:
                    query = MutationQuery(
                        gene=(row.get("gene") or "").strip(),
                        wt_aa=(row.get("wt_aa") or "").strip(),
                        pos=int((row.get("pos") or "").strip()),
                        mut_aa=(row.get("mut_aa") or "").strip(),
                    )
                    result = pipeline.run(query)
                    f = result.features
                    record = {
                        "gene": query.gene,
                        "wt_aa": query.wt_aa,
                        "pos": query.pos,
                        "mut_aa": query.mut_aa,
                        "label": (row.get("label") or "").strip(),
                        "uniprot_id": result.metadata.uniprot_id,
                        "structure_source": result.mapped.source,
                        "structure_version": result.mapped.structure_version,
                        "mapped_res_seq": result.mapped.mapped_res_seq,
                        "plddt_target": f.plddt_target,
                        "plddt_local_mean": f.plddt_local_mean,
                        "low_confidence_flag": f.low_confidence_flag,
                        "rsa": f.rsa,
                        "rsa_class": f.rsa_class,
                        "clash_count": f.clash_count,
                        "wt_clash_count": f.wt_clash_count,
                        "clash_delta": f.clash_delta,
                        "max_clash_overlap": f.max_clash_overlap,
                        "hbond_wt_count": f.hbond_wt_count,
                        "hbond_mut_count": f.hbond_mut_count,
                        "hbond_delta": f.hbond_delta,
                        "hbond_method": f.hbond_method,
                        "salt_bridge_delta": f.salt_bridge_delta,
                        "ddg_kcal_mol": f.ddg_kcal_mol,
                        "geometry_relaxed": f.geometry_relaxed,
                        "mutation_applied": f.mutation_applied,
                        "evidence_tags": f.evidence_tags,
                    }
                    writer.writerow({k: _csv_value(v) for k, v in record.items()})
                    out_handle.flush()
                    succeeded += 1
                    if progress:
                        progress(index, len(rows), query, "ok")
                except Exception as exc:
                    skipped += 1
                    error_type = type(exc).__name__
                    message = str(exc)
                    err_writer.writerow(
                        {
                            "row_number": index,
                            "gene": (query.gene if query else (row.get("gene") or "")),
                            "wt_aa": (query.wt_aa if query else (row.get("wt_aa") or "")),
                            "pos": (query.pos if query else (row.get("pos") or "")),
                            "mut_aa": (query.mut_aa if query else (row.get("mut_aa") or "")),
                            "error_type": error_type,
                            "error": message,
                        }
                    )
                    err_handle.flush()
                    if progress:
                        progress(index, len(rows), query, f"skip {error_type}: {message}")
                    if fail_fast:
                        raise
        temp_output.replace(output_csv)
        temp_errors.replace(errors_csv)
    finally:
        temp_output.unlink(missing_ok=True)
        temp_errors.unlink(missing_ok=True)
    # Keep an explicit empty errors CSV only if there were no errors; already written.
    return BatchSummary(
        output_csv=output_csv,
        errors_csv=errors_csv,
        total=len(rows),
        succeeded=succeeded,
        skipped=skipped,
    )

