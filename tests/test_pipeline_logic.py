from __future__ import annotations

import pytest

from vus_analyzer.pipeline import MDMode, PipelineOptions, VUSPipeline
from vus_analyzer.schemas import ScoreResult, StaticFeatureReport


def _score(value: float | None, gate: bool = True) -> ScoreResult:
    return ScoreResult(
        model_name="test", structural_risk_score=value, risk_tier="test",
        gate_passed=gate, gate_reason="test gate",
    )


def _pipeline(tmp_path, mode: MDMode) -> VUSPipeline:
    return VUSPipeline(
        PipelineOptions(work_dir=tmp_path / mode.value, weights_yaml=None, md_mode=mode)
    )


def test_auto_funnel_uses_gray_zone_and_refuses_low_confidence(tmp_path):
    p = _pipeline(tmp_path, MDMode.AUTO)
    healthy = StaticFeatureReport(
        plddt_target=88, confidence_available=True, geometry_relaxed=True,
        hbond_delta=1, clash_count=0,
    )
    trigger, reason = p._should_trigger_tier2_md(healthy, _score(0.5))
    assert trigger is True and "灰区" in reason
    trigger, _ = p._should_trigger_tier2_md(healthy, _score(0.95))
    assert trigger is False
    low = healthy.model_copy(update={"plddt_target": 40, "low_confidence_flag": True})
    trigger, reason = p._should_trigger_tier2_md(low, _score(0.5))
    assert trigger is False and "pLDDT" in reason
    unrelaxed = healthy.model_copy(update={"geometry_relaxed": False})
    trigger, reason = p._should_trigger_tier2_md(unrelaxed, _score(0.5))
    assert trigger is False and "未弛豫" in reason


def test_auto_without_weights_uses_conservative_hbond_trigger(tmp_path):
    p = _pipeline(tmp_path, MDMode.AUTO)
    suspicious = StaticFeatureReport(
        plddt_target=88, confidence_available=True, geometry_relaxed=True,
        hbond_delta=-2, clash_count=0,
    )
    trigger, reason = p._should_trigger_tier2_md(suspicious, None)
    assert trigger is True and "氢键" in reason
    trigger, _ = p._should_trigger_tier2_md(suspicious.model_copy(update={"clash_count": 1}), None)
    assert trigger is False
    trigger, _ = p._should_trigger_tier2_md(suspicious.model_copy(update={"hbond_delta": 1}), None)
    assert trigger is False


def test_full_relax_and_none_modes(tmp_path):
    healthy = StaticFeatureReport(
        plddt_target=88, confidence_available=True, geometry_relaxed=True, hbond_delta=0,
    )
    full, reason = _pipeline(tmp_path, MDMode.FULL)._should_trigger_tier2_md(healthy, None)
    assert full is True and "full" in reason
    for mode in (MDMode.NONE, MDMode.RELAX):
        trigger, reason = _pipeline(tmp_path, mode)._should_trigger_tier2_md(healthy, None)
        assert trigger is False and mode.value in reason
