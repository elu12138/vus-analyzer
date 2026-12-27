from __future__ import annotations

from pathlib import Path

from fastapi.testclient import TestClient

from vus_analyzer import web
from vus_analyzer.pipeline import MDMode


def _client() -> TestClient:
    return TestClient(web.app)


def test_index_and_health_are_available():
    client = _client()
    response = client.get("/")
    assert response.status_code == 200
    assert "VUS Structural Evidence Workbench" in response.text
    assert "开始分析" in response.text
    assert "research" in response.text.lower()
    health = client.get("/api/health").json()
    assert health["status"] == "ok"
    assert health["research_only"] is True
    assert set(health["optional"]) == {"openmm", "mdtraj"}


def test_form_validation_rejects_bad_mode_and_bad_range():
    client = _client()
    assert client.post("/api/analyze", data={"variant": "TP53 R175H", "md_mode": "bogus"}).status_code == 400
    assert client.post("/api/analyze", data={"variant": "TP53 R175H", "md_mode": "relax", "prod_ns": "0"}).status_code == 400
    assert client.post("/api/analyze", data={"variant": "x", "md_mode": "relax"}).status_code == 422


def _fake_run_job(job_id: str, mode: str, prod_ns: float) -> None:
    root = Path(web._work_dir())
    root.mkdir(parents=True, exist_ok=True)
    report = root / f"{job_id}.html"
    summary = root / f"{job_id}_summary.json"
    report.write_text("<html><body>stub report</body></html>", encoding="utf-8")
    summary.write_text('{"ok": true}', encoding="utf-8")
    web.store.update(
        job_id,
        status="done",
        stage="[6/6] 完成",
        result={
            "variant_label": "TP53 p.Arg175His",
            "gene": "TP53", "protein_change": "p.Arg175His", "uniprot_id": "P04637",
            "protein_name": "p53", "mapped": "Chain A:175", "structure_source": "AlphaFoldDB",
            "structure_version": "vtest", "clinvar_significance": "Pathogenic",
            "clinvar_review_status": "reviewed by expert panel", "clinvar_review_stars": 3,
            "plddt_target": 90.0, "plddt_local_mean": 88.0, "low_confidence_flag": False,
            "confidence_available": True, "rsa": 0.1, "rsa_class": "buried",
            "clash_count": 0, "wt_clash_count": 0, "clash_delta": 0, "max_clash_overlap": 0.0,
            "hbond_wt_count": 1, "hbond_mut_count": 0, "hbond_delta": -1,
            "hbond_method": "donor-H-acceptor_geometry", "ddg_kcal_mol": None,
            "geometry_relaxed": True, "geometry_quality": "relaxed_local",
            "evidence_tags": ["测试"], "score": None, "md_recommended": False,
            "md_executed": False, "md_reason": "test", "dynamic_features": None,
            "report_url": f"/report/{job_id}", "summary_url": f"/api/jobs/{job_id}/summary",
        },
        report_path=report, summary_path=summary, warnings=["test warning"],
    )


def test_async_job_flow_and_report_serving(monkeypatch, tmp_path):
    monkeypatch.setenv("VUS_WEB_WORK_DIR", str(tmp_path / "webdata"))
    monkeypatch.setattr(web, "_run_job", _fake_run_job)
    client = _client()
    response = client.post(
        "/api/analyze",
        data={"variant": "  TP53   R175H ", "md_mode": "relax", "prod_ns": "5"},
    )
    assert response.status_code == 202
    job_id = response.json()["job_id"]
    job = client.get(f"/api/jobs/{job_id}").json()
    assert job["status"] == "done"
    assert job["variant"] == "TP53 R175H"
    assert job["result"]["variant_label"] == "TP53 p.Arg175His"
    assert job["warnings"] == ["test warning"]
    report = client.get(f"/report/{job_id}")
    assert report.status_code == 200
    assert "text/html" in report.headers["content-type"]
    assert "stub report" in report.text
    summary = client.get(f"/api/jobs/{job_id}/summary")
    assert summary.status_code == 200
    assert summary.json() == {"ok": True}


def test_unknown_job_and_invalid_report_are_404():
    client = _client()
    assert client.get("/api/jobs/nope").status_code == 404
    assert client.get("/report/nope").status_code == 404
    assert client.get("/api/jobs/nope/summary").status_code == 404


def test_mode_enum_covers_documented_values():
    assert {m.value for m in MDMode} == {"none", "relax", "auto", "full"}
