from __future__ import annotations

from pathlib import Path

import pytest
import yaml

from vus_analyzer.config import ThresholdConfig
from vus_analyzer.errors import VusAnalyzerError
from vus_analyzer.schemas import StaticFeatureReport
from vus_analyzer.scoring.rules import CalibratedStructureScorer, raw_feature_map


def _write_weights(path: Path) -> Path:
    payload = {
        "meta": {
            "plddt_gate_threshold": 50.0,
            "recommended_risk_threshold": 0.5,
            "oof_roc_auc": 0.81,
            "training_rows": 100,
        },
        "intercept": -1.0,
        "features": {
            "plddt_target": {
                "weight_standardized": 1.0, "impute_median": 80.0,
                "scaler_mean": 80.0, "scaler_scale": 10.0,
            },
            "hbond_loss": {
                "weight_standardized": 2.0, "impute_median": 0.0,
                "scaler_mean": 0.0, "scaler_scale": 1.0,
            },
            "ddg_gated": {
                "weight_standardized": 0.5, "impute_median": 0.25,
                "scaler_mean": 0.1, "scaler_scale": 1.0,
            },
        },
    }
    path.write_text(yaml.safe_dump(payload, sort_keys=False), encoding="utf-8")
    return path


def _report(**overrides) -> StaticFeatureReport:
    base = dict(
        plddt_target=90.0,
        plddt_local_mean=88.0,
        low_confidence_flag=False,
        confidence_available=True,
        rsa=0.1,
        rsa_class="buried",
        clash_count=2,
        wt_clash_count=0,
        clash_delta=2,
        max_clash_overlap=1.0,
        hbond_wt_count=2,
        hbond_mut_count=0,
        hbond_delta=-2,
        ddg_kcal_mol=1.0,
        geometry_relaxed=True,
    )
    base.update(overrides)
    return StaticFeatureReport(**base)


def test_raw_features_gate_structural_terms_below_plddt_50():
    high = raw_feature_map(_report(), 50.0)
    low = raw_feature_map(_report(plddt_target=40.0, low_confidence_flag=True), 50.0)
    assert high["log_clash_count"] > 0
    assert high["hbond_loss"] == 2.0
    assert high["buriedness"] == pytest.approx(0.9, abs=1e-3)
    assert low["log_clash_count"] == 0.0
    assert low["max_clash_overlap"] == 0.0
    assert low["hbond_loss"] == 0.0
    assert low["ddg_gated"] == 0.0
    assert low["buriedness"] == 0.0
    assert low["plddt_target"] == 40.0


def test_score_is_sum_of_contributions_and_is_research_only(tmp_path):
    scorer = CalibratedStructureScorer(_write_weights(tmp_path / "w.yaml"))
    report = _report()
    result = scorer.score(report)
    assert result.gate_passed is True
    assert result.structural_risk_score is not None
    assert 0.0 <= result.structural_risk_score <= 1.0
    assert result.logit == pytest.approx(scorer.intercept + sum(result.feature_contributions_log_odds.values()), abs=1e-3)
    expected_logit = -1.0 + 1.0 * ((90 - 80) / 10) + 2.0 * 2.0 + 0.5 * ((1.0 - 0.1) / 1.0)
    assert result.logit == pytest.approx(expected_logit, abs=1e-3)
    assert "不是临床致病概率" in result.warnings[0]
    assert result.model_metadata["oof_roc_auc"] == 0.81


@pytest.mark.parametrize(
    "overrides, gate_fragment",
    [
        ({"low_confidence_flag": True, "plddt_target": 40.0}, "低于门控阈值"),
        ({"confidence_available": False, "plddt_target": None}, "置信度不可用"),
        ({"geometry_relaxed": False, "geometry_quality": "unrelaxed_template"}, "未经局部能量最小化"),
    ],
)
def test_failed_gate_withholds_probability(tmp_path, overrides, gate_fragment):
    scorer = CalibratedStructureScorer(_write_weights(tmp_path / "w.yaml"))
    result = scorer.score(_report(**overrides))
    assert result.gate_passed is False
    assert result.structural_risk_score is None
    assert result.logit is None
    assert result.feature_contributions_log_odds == {}
    assert gate_fragment in result.gate_reason


def test_missing_ddg_is_imputed_with_explicit_warning(tmp_path):
    scorer = CalibratedStructureScorer(_write_weights(tmp_path / "w.yaml"))
    result = scorer.score(_report(ddg_kcal_mol=None))
    assert result.gate_passed is True
    assert result.structural_risk_score is not None
    assert "ddg_gated" in result.model_metadata["imputed_features"]
    assert any("中位数填补" in w for w in result.warnings)


def test_invalid_weights_file_fails_loudly(tmp_path):
    bad = tmp_path / "bad.yaml"
    bad.write_text("meta: {}\n", encoding="utf-8")
    with pytest.raises(VusAnalyzerError):
        CalibratedStructureScorer(bad)
    with pytest.raises(VusAnalyzerError):
        CalibratedStructureScorer(tmp_path / "missing.yaml")
