"""Lightweight FastAPI research console for the VUS workbench."""

from __future__ import annotations

import argparse
import logging
import os
import threading
import traceback
import uuid
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import uvicorn
from fastapi import BackgroundTasks, FastAPI, Form, HTTPException, Request
from fastapi.responses import FileResponse, HTMLResponse, JSONResponse
from fastapi.templating import Jinja2Templates

from vus_analyzer import __version__
from vus_analyzer.errors import VusAnalyzerError
from vus_analyzer.pipeline import MDMode, PipelineOptions, VUSPipeline

logger = logging.getLogger(__name__)

ROOT = Path(__file__).resolve().parent
templates = Jinja2Templates(directory=str(ROOT / "reporting" / "templates"))
app = FastAPI(
    title="VUS Structural Evidence Workbench",
    version=__version__,
    description="仅供科研的 VUS 结构证据工作台；不提供临床诊断或 ACMG/AMP 自动分类。",
)


def _now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


@dataclass
class Job:
    id: str
    variant: str
    status: str = "queued"
    stage: str = "排队等待"
    created_at: str = field(default_factory=_now)
    finished_at: str | None = None
    error: str | None = None
    result: dict[str, Any] | None = None
    report_path: Path | None = None
    summary_path: Path | None = None
    warnings: list[str] = field(default_factory=list)


class JobStore:
    def __init__(self) -> None:
        self._jobs: dict[str, Job] = {}
        self._lock = threading.Lock()

    def create(self, variant: str) -> Job:
        job = Job(id=uuid.uuid4().hex[:12], variant=variant)
        with self._lock:
            self._jobs[job.id] = job
        return job

    def get(self, job_id: str) -> Job | None:
        with self._lock:
            return self._jobs.get(job_id)

    def update(self, job_id: str, **changes: Any) -> None:
        with self._lock:
            job = self._jobs.get(job_id)
            if not job:
                return
            for key, value in changes.items():
                setattr(job, key, value)

    @staticmethod
    def snapshot(job: Job) -> dict[str, Any]:
        return {
            "id": job.id,
            "variant": job.variant,
            "status": job.status,
            "stage": job.stage,
            "created_at": job.created_at,
            "finished_at": job.finished_at,
            "error": job.error,
            "warnings": job.warnings[:12],
            "result": job.result,
        }


store = JobStore()


def _work_dir() -> Path:
    return Path(os.environ.get("VUS_WEB_WORK_DIR", "data/web"))


def _weights_path() -> Path | None:
    env = os.environ.get("VUS_WEIGHTS_YAML")
    if env:
        return Path(env)
    default = Path("configs/calibrated_weights.yaml")
    return default if default.is_file() else None


def _run_job(job_id: str, mode: str, prod_ns: float) -> None:
    try:
        store.update(job_id, status="running", stage="初始化跨库检索")
        options = PipelineOptions(
            work_dir=_work_dir(),
            weights_yaml=_weights_path(),
            thresholds_path=(
                Path(os.environ["VUS_THRESHOLDS_YAML"])
                if os.environ.get("VUS_THRESHOLDS_YAML")
                else None
            ),
            md_mode=MDMode(mode),
            prod_ns=float(prod_ns),
        )
        pipeline = VUSPipeline(options)
        job = store.get(job_id)
        if not job:
            return
        result = pipeline.run(job.variant, on_stage=lambda message: store.update(job_id, stage=message))
        metadata, features = result.metadata, result.features
        warnings = list(dict.fromkeys(metadata.retrieval_warnings + features.warnings))
        if result.md_error:
            warnings.append(f"Tier 2 MD 未执行/失败：{result.md_error}")
        score = result.score_result
        summary = {
            "variant_label": metadata.query.label,
            "gene": metadata.query.gene,
            "protein_change": metadata.query.protein_hgvs,
            "uniprot_id": metadata.uniprot_id,
            "protein_name": metadata.protein_name,
            "mapped": f"Chain {result.mapped.chain_id}:{result.mapped.mapped_res_seq}",
            "structure_source": result.mapped.source,
            "structure_version": result.mapped.structure_version,
            "alignment_identity": result.mapped.alignment_identity,
            "clinvar_significance": metadata.clinvar_significance,
            "clinvar_review_status": metadata.clinvar_review_status,
            "clinvar_review_stars": metadata.clinvar_review_stars,
            "clinvar_conflicts": metadata.clinvar_conflicts,
            "gnomad_af": metadata.gnomad_af,
            "rsid": metadata.rsid,
            "hgvs_c": metadata.hgvs_c,
            "plddt_target": features.plddt_target,
            "plddt_local_mean": features.plddt_local_mean,
            "low_confidence_flag": features.low_confidence_flag,
            "confidence_available": features.confidence_available,
            "rsa": features.rsa,
            "rsa_class": features.rsa_class,
            "clash_count": features.clash_count,
            "wt_clash_count": features.wt_clash_count,
            "clash_delta": features.clash_delta,
            "max_clash_overlap": features.max_clash_overlap,
            "hbond_wt_count": features.hbond_wt_count,
            "hbond_mut_count": features.hbond_mut_count,
            "hbond_delta": features.hbond_delta,
            "hbond_method": features.hbond_method,
            "ddg_kcal_mol": features.ddg_kcal_mol,
            "geometry_relaxed": features.geometry_relaxed,
            "geometry_quality": features.geometry_quality,
            "evidence_tags": features.evidence_tags,
            "score": score.model_dump(mode="json") if score else None,
            "md_recommended": result.md_recommended,
            "md_executed": result.md_triggered,
            "md_reason": result.md_decision_reason,
            "dynamic_features": (
                result.dynamic_features.model_dump(mode="json") if result.dynamic_features else None
            ),
            "report_url": f"/report/{job_id}",
            "summary_url": f"/api/jobs/{job_id}/summary",
        }
        store.update(
            job_id,
            status="done",
            stage="分析完成，报告已生成" if result.report_path else "分析完成",
            finished_at=_now(),
            result=summary,
            report_path=result.report_path,
            summary_path=result.summary_json_path,
            warnings=warnings,
        )
    except VusAnalyzerError as exc:
        logger.info("job %s rejected: %s", job_id, exc)
        store.update(
            job_id, status="error", stage="分析中止", finished_at=_now(),
            error=f"{type(exc).__name__}: {exc}",
        )
    except Exception as exc:  # keep the API predictable; log stack server-side
        logger.error("job %s crashed: %s\n%s", job_id, exc, traceback.format_exc())
        store.update(
            job_id, status="error", stage="内部错误", finished_at=_now(),
            error=f"内部错误 {type(exc).__name__}: {exc}",
        )


@app.get("/", response_class=HTMLResponse)
def index(request: Request) -> HTMLResponse:
    return templates.TemplateResponse(
        request,
        "index.html",
        {
            "version": __version__,
            "examples": ["TP53 R175H", "TP53 R175C", "NM_000546.6:c.524G>A", "rs28934578"],
        },
    )


@app.post("/api/analyze")
def start_analysis(
    background_tasks: BackgroundTasks,
    variant: str = Form(..., min_length=2, max_length=240),
    md_mode: str = Form("relax"),
    prod_ns: float = Form(5.0),
) -> JSONResponse:
    normalized = " ".join(variant.strip().split())
    if len(normalized) < 2:
        raise HTTPException(status_code=400, detail="请输入有效的变异，例如 TP53 R175H")
    try:
        mode = MDMode(md_mode.lower()).value
    except ValueError as exc:
        raise HTTPException(status_code=400, detail="md_mode 必须是 none/relax/auto/full") from exc
    if not (0.001 <= float(prod_ns) <= 1000):
        raise HTTPException(status_code=400, detail="prod_ns 必须在 0.001–1000 ns 之间")
    job = store.create(normalized)
    background_tasks.add_task(_run_job, job.id, mode, float(prod_ns))
    return JSONResponse({"job_id": job.id, "status": job.status}, status_code=202)


@app.get("/api/jobs/{job_id}")
def job_status(job_id: str) -> dict[str, Any]:
    job = store.get(job_id)
    if not job:
        raise HTTPException(status_code=404, detail="任务不存在或服务已重启")
    return store.snapshot(job)


@app.get("/api/jobs/{job_id}/summary")
def job_summary(job_id: str) -> FileResponse:
    job = store.get(job_id)
    if not job or not job.summary_path or not Path(job.summary_path).is_file() or job.status != "done":
        raise HTTPException(status_code=404, detail="摘要尚未生成或任务不存在")
    return FileResponse(
        job.summary_path, media_type="application/json", filename=f"{job_id}_summary.json"
    )


@app.get("/report/{job_id}")
def report(job_id: str) -> FileResponse:
    job = store.get(job_id)
    if not job or job.status != "done" or not job.report_path:
        raise HTTPException(status_code=404, detail="报告尚未生成或任务不存在（内存任务在服务重启后失效）")
    path = Path(job.report_path)
    if not path.is_file():
        raise HTTPException(status_code=404, detail="报告文件不存在")
    return FileResponse(path, media_type="text/html; charset=utf-8")


@app.get("/api/health")
def health() -> dict[str, Any]:
    import importlib.util

    return {
        "status": "ok",
        "version": __version__,
        "research_only": True,
        "optional": {
            "openmm": bool(importlib.util.find_spec("openmm")),
            "mdtraj": bool(importlib.util.find_spec("mdtraj")),
        },
        "work_dir": str(_work_dir()),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="VUS 结构证据工作台 Web 控制台（仅供科研）")
    parser.add_argument("--host", default=os.environ.get("VUS_WEB_HOST", "127.0.0.1"))
    parser.add_argument("--port", type=int, default=int(os.environ.get("VUS_WEB_PORT", "8765")))
    parser.add_argument("--log-level", default="info")
    args = parser.parse_args()
    uvicorn.run("vus_analyzer.web:app", host=args.host, port=args.port, log_level=args.log_level)


if __name__ == "__main__":
    main()
