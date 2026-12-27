"""Load exported logistic weights and produce an interpretable gated score.

The score is a *research structural perturbation score*, not a clinical
pathogenicity probability.  No probability is emitted when the pLDDT or
geometry quality gates fail.
"""

from __future__ import annotations

import math
from pathlib import Path
from typing import Any

import yaml

from vus_analyzer.config import ThresholdConfig, load_thresholds
from vus_analyzer.errors import VusAnalyzerError
from vus_analyzer.schemas import ScoreResult, StaticFeatureReport


def raw_feature_map(f: StaticFeatureReport, gate_threshold: float = 50.0) -> dict[str, float | None]:
    """Transform a feature report into the exact columns used during calibration."""
    plddt = f.plddt_target if f.plddt_target is not None else 0.0
    gate = 1.0 if (f.confidence_available and plddt >= gate_threshold) else 0.0
    return {
        "plddt_target": min(max(float(plddt), 0.0), 100.0),
        "plddt_local_mean": (
            min(max(float(f.plddt_local_mean), 0.0), 100.0)
            if f.plddt_local_mean is not None
            else None
        ),
        "log_clash_count": math.log1p(min(max(int(f.clash_count), 0), 50)) * gate,
        "max_clash_overlap": min(max(float(f.max_clash_overlap), 0.0), 3.0) * gate,
        "hbond_loss": min(max(-int(f.hbond_delta), 0), 8) * gate,
        "ddg_gated": (
            min(max(float(f.ddg_kcal_mol), -5.0), 10.0) * gate
            if f.ddg_kcal_mol is not None
            else None
        ),
        "buriedness": (
            (1.0 - min(max(float(f.rsa), 0.0), 1.0)) * gate if f.rsa is not None else None
        ),
    }


class CalibratedStructureScorer:
    """Apply a ClinVar-calibrated logistic model and refuse low-confidence output."""

    def __init__(
        self,
        weights_yaml: Path | str = Path("configs/calibrated_weights.yaml"),
        thresholds: ThresholdConfig | None = None,
    ) -> None:
        self.path = Path(weights_yaml)
        self.thresholds = thresholds or load_thresholds()
        try:
            cfg = yaml.safe_load(self.path.read_text(encoding="utf-8"))
        except FileNotFoundError as exc:
            raise VusAnalyzerError(f"校准权重文件不存在：{self.path}") from exc
        except yaml.YAMLError as exc:
            raise VusAnalyzerError(f"校准权重 YAML 无法解析：{exc}") from exc
        if not isinstance(cfg, dict) or "features" not in cfg or "intercept" not in cfg:
            raise VusAnalyzerError(
                "校准权重格式无效：需要顶层 intercept 与 features（可由 scripts/calibrate_weights.py 导出）"
            )
        meta = cfg.get("meta") or {}
        self.gate_threshold = float(meta.get("plddt_gate_threshold", 50.0))
        threshold = meta.get("recommended_risk_threshold")
        self.threshold = float(threshold) if threshold is not None else float(self.thresholds.scoring.gray_zone_high)
        self.features_cfg: dict[str, dict[str, Any]] = cfg["features"]
        self.intercept = float(cfg["intercept"])
        for name, spec in self.features_cfg.items():
            for key in ("weight_standardized", "impute_median", "scaler_mean", "scaler_scale"):
                if key not in spec:
                    raise VusAnalyzerError(f"权重特征 {name} 缺少字段 {key}")
        self.meta = meta

    def score(self, f: StaticFeatureReport) -> ScoreResult:
        reasons: list[str] = []
        if not f.confidence_available or f.plddt_target is None:
            reasons.append("结构置信度不可用（缺少 AlphaFold pLDDT）")
        elif f.plddt_target < self.gate_threshold:
            reasons.append(
                f"目标位点 pLDDT={f.plddt_target:.1f} 低于门控阈值 {self.gate_threshold:.0f}"
            )
        if self.thresholds.scoring.require_relaxed_geometry and not f.geometry_relaxed:
            reasons.append("突变侧链未经局部能量最小化（快速模式），几何可能含建模伪影")
        if reasons:
            return ScoreResult(
                model_name="ClinVar-calibrated logistic structural perturbation score",
                structural_risk_score=None,
                risk_tier="结构置信度/几何门控未通过：不输出结构风险分数",
                gate_passed=False,
                gate_reason="；".join(reasons),
                threshold=self.threshold,
                warnings=[
                    "门控失败时未计算/未展示概率；研究用结构评分不能直接等同 ACMG/AMP PP3/BP4。"
                ],
                model_metadata=self._public_meta(),
            )

        raw = raw_feature_map(f, self.gate_threshold)
        imputed: dict[str, Any] = {}
        contributions: dict[str, float] = {}
        logit = self.intercept
        for name, spec in self.features_cfg.items():
            value = raw.get(name)
            if value is None or not math.isfinite(float(value)):
                value = float(spec["impute_median"])
                imputed[name] = {
                    "reason": "missing_or_nonfinite_input",
                    "impute_median": float(spec["impute_median"]),
                }
            mean = float(spec["scaler_mean"])
            scale = float(spec["scaler_scale"]) or 1.0
            z = (float(value) - mean) / scale
            contribution = z * float(spec["weight_standardized"])
            contributions[name] = round(contribution, 4)
            logit += contribution
        logit = max(-50.0, min(50.0, float(logit)))
        prob = 1.0 / (1.0 + math.exp(-logit))
        high = prob >= self.threshold
        warnings = [
            "这是研究用结构扰动相对分数，不是临床致病概率；未在独立外部队列验证，不能据此作诊断或直接映射 ACMG/AMP PP3/BP4。"
        ]
        if imputed:
            warnings.append(
                "部分特征缺失并按训练集中位数填补：" + "、".join(sorted(imputed)) + "。"
            )
        return ScoreResult(
            model_name="ClinVar-calibrated logistic structural perturbation score",
            structural_risk_score=round(prob, 4),
            risk_tier="高于校准阈值：高结构扰动风险（研究用）" if high else "低于校准阈值：低/中结构扰动风险（研究用）",
            gate_passed=True,
            gate_reason="pLDDT 与局部几何质量门控通过",
            logit=round(logit, 4),
            threshold=self.threshold,
            feature_contributions_log_odds=contributions,
            warnings=warnings,
            model_metadata={**self._public_meta(), "imputed_features": imputed},
        )

    def _public_meta(self) -> dict[str, Any]:
        allowed = {
            "training_rows", "unique_genes", "cv_strategy", "oof_roc_auc", "oof_pr_auc",
            "oof_brier", "recommended_risk_threshold", "plddt_gate_threshold", "trained_at",
            "feature_names", "source_dataset", "random_seed", "n_splits",
        }
        return {k: v for k, v in self.meta.items() if k in allowed}
