#!/usr/bin/env python3
"""Gene-grouped, leakage-aware calibration of structural perturbation weights.

The script:
  1. validates a feature matrix produced by ``vus-analyze batch``;
  2. engineers physically oriented features with a pLDDT gate;
  3. evaluates L2 logistic regression and a tree control using
     StratifiedGroupKFold grouped by gene (no gene spans train/validation);
  4. writes ROC/PR/calibration plots and OOF predictions for audit; and
  5. exports a portable YAML usable by ``CalibratedStructureScorer`` without
     scikit-learn at inference time.

This is a research calibration on ClinVar-derived data, not a clinical-grade
classification model.  Thresholds are selected on OOF predictions and are
optimistic without external validation.
"""

from __future__ import annotations

import argparse
import hashlib
import inspect
import json
import math
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import yaml
from sklearn.base import clone
from sklearn.calibration import calibration_curve
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    average_precision_score,
    brier_score_loss,
    precision_recall_curve,
    roc_auc_score,
    roc_curve,
)
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

DEFAULT_GATE = 50.0
REQUIRED = [
    "gene", "label", "plddt_target", "plddt_local_mean", "clash_count",
    "max_clash_overlap", "hbond_delta",
]


def _bool_series(series: pd.Series) -> pd.Series:
    if series.dtype == bool:
        return series
    return series.astype(str).str.strip().str.lower().isin(["true", "1", "yes", "y"])


def engineer_features(
    df: pd.DataFrame,
    gate_threshold: float,
    allowed_missing_fraction: float = 0.5,
) -> tuple[pd.DataFrame, list[str], dict[str, Any]]:
    """Create the exact features used by the portable scorer."""
    feat = pd.DataFrame(index=df.index)
    plddt = pd.to_numeric(df["plddt_target"], errors="coerce").clip(0, 100)
    gate = (plddt >= gate_threshold).astype(float)
    feat["plddt_target"] = plddt
    feat["plddt_local_mean"] = pd.to_numeric(df["plddt_local_mean"], errors="coerce").clip(0, 100)
    feat["log_clash_count"] = np.log1p(
        pd.to_numeric(df["clash_count"], errors="coerce").fillna(0).clip(0, 50)
    ) * gate
    feat["max_clash_overlap"] = pd.to_numeric(
        df["max_clash_overlap"], errors="coerce"
    ).fillna(0).clip(0, 3) * gate
    feat["hbond_loss"] = (
        -pd.to_numeric(df["hbond_delta"], errors="coerce").fillna(0)
    ).clip(0, 8) * gate

    optional: dict[str, Any] = {}
    min_observed = 1.0 - float(allowed_missing_fraction)
    if "ddg_kcal_mol" in df.columns:
        ddg = pd.to_numeric(df["ddg_kcal_mol"], errors="coerce")
        observed = float(ddg.notna().mean())
        optional["ddg_gated"] = {"observed_fraction": round(observed, 4), "threshold": min_observed}
        if observed >= min_observed and observed > 0:
            feat["ddg_gated"] = ddg.clip(-5, 10) * gate
    if "rsa" in df.columns:
        rsa = pd.to_numeric(df["rsa"], errors="coerce")
        observed = float(rsa.notna().mean())
        optional["buriedness"] = {"observed_fraction": round(observed, 4), "threshold": min_observed}
        if observed >= min_observed and observed > 0:
            feat["buriedness"] = (1.0 - rsa.clip(0, 1)) * gate
    return feat, list(feat.columns), optional


def _make_lr(seed: int) -> Pipeline:
    # scikit-learn 1.10 renamed C -> alpha (C is still accepted but warns);
    # keep the script usable on both old and new supported versions.
    lr_params = inspect.signature(LogisticRegression).parameters
    regularization = {"alpha": 1.0} if "alpha" in lr_params else {"C": 1.0}
    return Pipeline(
        [
            ("imputer", SimpleImputer(strategy="median")),
            ("scaler", StandardScaler()),
            (
                "clf",
                LogisticRegression(
                    max_iter=3000, solver="lbfgs", random_state=seed, **regularization
                ),
            ),
        ]
    )


def _make_gb(seed: int) -> Pipeline:
    return Pipeline(
        [
            ("imputer", SimpleImputer(strategy="median")),
            (
                "clf",
                HistGradientBoostingClassifier(
                    max_depth=3,
                    learning_rate=0.05,
                    max_iter=300,
                    l2_regularization=1.0,
                    early_stopping=False,
                    random_state=seed,
                ),
            ),
        ]
    )


def _safe_auc(y: np.ndarray, pred: np.ndarray) -> float | None:
    if len(np.unique(y)) < 2:
        return None
    return float(roc_auc_score(y, pred))


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def evaluate_and_calibrate(
    feature_csv: Path,
    out_yaml: Path,
    report_dir: Path,
    *,
    n_splits: int = 5,
    seed: int = 42,
    gate_threshold: float = DEFAULT_GATE,
    allow_unrelaxed: bool = False,
    allowed_missing_fraction: float = 0.5,
) -> dict[str, Any]:
    feature_csv = Path(feature_csv)
    out_yaml = Path(out_yaml)
    report_dir = Path(report_dir)
    if not feature_csv.is_file():
        raise FileNotFoundError(f"特征表不存在: {feature_csv}")

    df = pd.read_csv(feature_csv, low_memory=False)
    missing_columns = [c for c in REQUIRED if c not in df.columns]
    if missing_columns:
        raise ValueError(f"特征表缺少必要列: {missing_columns}")
    original_rows = len(df)
    if original_rows == 0:
        raise ValueError("特征表为空")

    # Geometry gate: only relaxed, validated mutant coordinates are score-eligible.
    if "geometry_relaxed" in df.columns:
        relaxed = _bool_series(df["geometry_relaxed"])
        if not allow_unrelaxed:
            df = df[relaxed].copy()
        else:
            print("WARNING: --allow-unrelaxed is set; exported scorer requires relaxed geometry and would gate these rows out")
    elif not allow_unrelaxed:
        raise ValueError(
            "特征表缺少 geometry_relaxed 列；无法确认突变体几何是否弛豫。"
            "请使用 `vus-analyze batch --md-mode relax`，或显式传 --allow-unrelaxed 仅做探索。"
        )
    if "mutation_applied" in df.columns:
        applied = _bool_series(df["mutation_applied"])
        df = df[applied].copy()
    df["label"] = pd.to_numeric(df["label"], errors="coerce")
    df = df[df["label"].isin([0, 1])].copy()
    df["label"] = df["label"].astype(int)
    df["gene"] = df["gene"].astype(str).str.strip().str.upper()
    df = df[df["gene"].notna() & (df["gene"] != "") & (df["gene"] != "NAN")].copy()
    if "wt_aa" in df.columns and "pos" in df.columns and "mut_aa" in df.columns:
        variant_key = ["gene", "wt_aa", "pos", "mut_aa"]
        if df.duplicated(subset=variant_key).any():
            print(f"removing {int(df.duplicated(subset=variant_key).sum())} duplicate protein-level rows")
            df = df.drop_duplicates(subset=variant_key, keep="first").copy()
    df = df.reset_index(drop=True)
    if len(df) < 20:
        raise ValueError(f"可用于校准的已弛豫样本仅 {len(df)} 条；至少需要 20 条和足够的独立基因")
    if df["label"].nunique() < 2:
        raise ValueError("标签必须同时包含致病(1)和良性(0)；当前只有一类")
    if df["plddt_target"].isna().mean() > 0.5:
        raise ValueError("plddt_target 缺失超过 50%，不能可靠地拟合 pLDDT 门控模型")

    X, feature_names, optional_info = engineer_features(
        df, gate_threshold, allowed_missing_fraction=allowed_missing_fraction
    )
    if not feature_names:
        raise ValueError("没有可用的特征列")
    y = df["label"].to_numpy(dtype=int)
    groups = df["gene"].to_numpy()
    n_genes = int(df["gene"].nunique())
    if n_genes < n_splits:
        raise ValueError(f"独立基因数 {n_genes} 小于 n_splits={n_splits}，无法进行基因分组交叉验证")
    for cls in (0, 1):
        if int((y == cls).sum()) < n_splits:
            raise ValueError(f"类别 {cls} 样本数不足以进行 {n_splits} 折分层分组 CV")

    cv = StratifiedGroupKFold(n_splits=n_splits, shuffle=True, random_state=seed)
    folds = list(cv.split(X, y, groups))
    for fold, (tr_idx, va_idx) in enumerate(folds, start=1):
        if set(groups[tr_idx]) & set(groups[va_idx]):
            raise AssertionError(f"基因泄露防护失败：fold {fold} 有基因同时出现在训练与验证集")

    oof_lr = np.full(len(df), np.nan)
    oof_gb = np.full(len(df), np.nan)
    fold_rows: list[dict[str, Any]] = []
    for fold, (tr_idx, va_idx) in enumerate(folds, start=1):
        lr = _make_lr(seed)
        gb = _make_gb(seed)
        lr.fit(X.iloc[tr_idx], y[tr_idx])
        gb.fit(X.iloc[tr_idx], y[tr_idx])
        pred_lr = lr.predict_proba(X.iloc[va_idx])[:, 1]
        pred_gb = gb.predict_proba(X.iloc[va_idx])[:, 1]
        oof_lr[va_idx] = pred_lr
        oof_gb[va_idx] = pred_gb
        auc_lr = _safe_auc(y[va_idx], pred_lr)
        auc_gb = _safe_auc(y[va_idx], pred_gb)
        fold_rows.append(
            {
                "fold": fold,
                "train_rows": int(len(tr_idx)),
                "validation_rows": int(len(va_idx)),
                "train_genes": int(len(set(groups[tr_idx]))),
                "validation_genes": int(len(set(groups[va_idx]))),
                "lr_roc_auc": None if auc_lr is None else round(auc_lr, 4),
                "gb_roc_auc": None if auc_gb is None else round(auc_gb, 4),
            }
        )
        print(f"[Fold {fold}] LR AUC={auc_lr if auc_lr is not None else 'N/A'} GB AUC={auc_gb if auc_gb is not None else 'N/A'} "
              f"(validation genes={len(set(groups[va_idx]))})")
    if np.isnan(oof_lr).any() or np.isnan(oof_gb).any():
        raise AssertionError("OOF 预测未覆盖全部样本")

    auc_lr = float(roc_auc_score(y, oof_lr))
    pr_lr = float(average_precision_score(y, oof_lr))
    brier_lr = float(brier_score_loss(y, oof_lr))
    auc_gb = float(roc_auc_score(y, oof_gb))
    pr_gb = float(average_precision_score(y, oof_gb))
    fold_aucs = [row["lr_roc_auc"] for row in fold_rows if row["lr_roc_auc"] is not None]
    fpr, tpr, thresholds = roc_curve(y, oof_lr)
    finite = np.isfinite(thresholds)
    j_scores = tpr - fpr
    j_scores = np.where(finite, j_scores, -np.inf)
    best_idx = int(np.argmax(j_scores))
    best_threshold = float(thresholds[best_idx])
    pred_at_best = oof_lr >= best_threshold
    tp = int(np.sum(pred_at_best & (y == 1)))
    fp = int(np.sum(pred_at_best & (y == 0)))
    tn = int(np.sum(~pred_at_best & (y == 0)))
    fn = int(np.sum(~pred_at_best & (y == 1)))
    sensitivity = tp / (tp + fn) if (tp + fn) else None
    specificity = tn / (tn + fp) if (tn + fp) else None
    print(
        f"\n=== {n_splits} 折基因分组 CV（OOF） ===\n"
        f"LR: ROC-AUC={auc_lr:.4f} (±{np.std(fold_aucs):.4f}) PR-AUC={pr_lr:.4f} Brier={brier_lr:.4f}\n"
        f"GB: ROC-AUC={auc_gb:.4f} PR-AUC={pr_gb:.4f}\n"
        f"Youden 阈值={best_threshold:.4f} sensitivity={sensitivity:.3f} specificity={specificity:.3f}"
    )

    strata: dict[str, Any] = {}
    plddt = pd.to_numeric(df["plddt_target"], errors="coerce").to_numpy()
    strata_defs = {
        "plddt_ge_70": plddt >= 70,
        "plddt_50_to_70": (plddt >= 50) & (plddt < 70),
        "plddt_lt_50": plddt < 50,
    }
    for name, mask in strata_defs.items():
        both = len(np.unique(y[mask])) == 2
        strata[name] = {
            "n": int(mask.sum()),
            "positive": int((y[mask] == 1).sum()),
            "roc_auc": round(float(roc_auc_score(y[mask], oof_lr[mask])), 4) if both else None,
            "note": None if both else "single class or too few samples; AUC not estimated",
        }
        print(f"  {name}: n={int(mask.sum())} ROC-AUC={strata[name]['roc_auc']}")

    # Descriptive single-feature baselines (not group-CV estimates; do not compare naively).
    univariate: dict[str, Any] = {}
    for name in feature_names:
        values = X[name].to_numpy(dtype=float)
        if np.isnan(values).all() or len(np.unique(y)) < 2:
            univariate[name] = None
            continue
        values = np.where(np.isnan(values), np.nanmedian(values), values)
        univariate[name] = round(float(roc_auc_score(y, values)), 4)

    report_dir.mkdir(parents=True, exist_ok=True)
    # Three-panel plot: ROC, PR, calibration.
    fig, axes = plt.subplots(1, 3, figsize=(16.5, 4.8), dpi=150)
    axes[0].plot(fpr, tpr, color="#0e7490", lw=2.3, label=f"LR OOF (AUC {auc_lr:.3f})")
    gb_fpr, gb_tpr, _ = roc_curve(y, oof_gb)
    axes[0].plot(gb_fpr, gb_tpr, color="#7c3aed", lw=1.7, ls="--", label=f"GB control (AUC {auc_gb:.3f})")
    axes[0].plot([0, 1], [0, 1], color="#94a3b8", lw=1, ls=":")
    axes[0].set(xlabel="False positive rate", ylabel="True positive rate", title="ROC · gene-grouped OOF")
    axes[0].legend(loc="lower right", fontsize=8)
    p_lr, r_lr, _ = precision_recall_curve(y, oof_lr)
    p_gb, r_gb, _ = precision_recall_curve(y, oof_gb)
    axes[1].plot(r_lr, p_lr, color="#0e7490", lw=2.2, label=f"LR (AP {pr_lr:.3f})")
    axes[1].plot(r_gb, p_gb, color="#7c3aed", lw=1.6, ls="--", label=f"GB (AP {pr_gb:.3f})")
    axes[1].axhline(y.mean(), color="#94a3b8", lw=1, ls=":")
    axes[1].set(xlabel="Recall", ylabel="Precision", title="Precision–recall · gene-grouped OOF")
    axes[1].legend(loc="lower left", fontsize=8)
    try:
        prob_true, prob_pred = calibration_curve(y, oof_lr, n_bins=8, strategy="quantile")
        axes[2].plot(prob_pred, prob_true, marker="o", color="#0e7490", lw=2, label=f"LR (Brier {brier_lr:.3f})")
    except Exception as exc:
        axes[2].text(0.5, 0.5, f"calibration curve unavailable:\n{exc}", ha="center", va="center", transform=axes[2].transAxes)
    axes[2].plot([0, 1], [0, 1], color="#94a3b8", lw=1, ls=":")
    axes[2].set(xlabel="Mean predicted research score", ylabel="Observed pathogenic fraction", title="Reliability · OOF")
    axes[2].legend(loc="upper left", fontsize=8)
    for ax in axes:
        ax.grid(alpha=0.2)
    fig.suptitle(f"ClinVar missense benchmark · gene-grouped {n_splits}-fold OOF (research use only)", y=1.02)
    fig.tight_layout()
    fig_path = report_dir / "calibration_benchmark.png"
    fig.savefig(fig_path, bbox_inches="tight")
    plt.close(fig)

    oof_df = df[[c for c in ["gene", "wt_aa", "pos", "mut_aa", "label"] if c in df.columns]].copy()
    oof_df["oof_lr_score"] = oof_lr
    oof_df["oof_gb_score"] = oof_gb
    oof_path = report_dir / "calibration_oof_predictions.csv"
    oof_df.to_csv(oof_path, index=False)

    # Fit the final portable logistic model on all eligible rows.
    final = _make_lr(seed)
    final.fit(X, y)
    imputer: SimpleImputer = final.named_steps["imputer"]
    scaler: StandardScaler = final.named_steps["scaler"]
    clf: LogisticRegression = final.named_steps["clf"]
    trained_at = datetime.now(timezone.utc).isoformat(timespec="seconds")
    payload: dict[str, Any] = {
        "model_type": "plddt_gated_logistic_regression_v1",
        "meta": {
            "training_rows": int(len(df)),
            "original_rows_in_input": int(original_rows),
            "unique_genes": n_genes,
            "cv_strategy": f"StratifiedGroupKFold(n_splits={n_splits}, group=gene, shuffle=True, random_state={seed})",
            "n_splits": int(n_splits),
            "random_seed": int(seed),
            "oof_roc_auc": round(auc_lr, 4),
            "oof_pr_auc": round(pr_lr, 4),
            "oof_brier": round(brier_lr, 4),
            "gb_control_oof_roc_auc": round(auc_gb, 4),
            "gb_control_oof_pr_auc": round(pr_gb, 4),
            "recommended_risk_threshold": round(best_threshold, 6),
            "threshold_selection": "Youden J on OOF predictions; optimistic without external validation",
            "plddt_gate_threshold": float(gate_threshold),
            "feature_names": feature_names,
            "optional_features": optional_info,
            "source_dataset": str(feature_csv),
            "source_dataset_sha256": _sha256(feature_csv),
            "trained_at": trained_at,
            "research_use_only": True,
            "notes": [
                "The target is ClinVar pathogenic vs benign, not clinical diagnosis.",
                "Same-gene samples never cross folds; this is a gene-grouped OOF estimate.",
                "The score is not externally validated and is not a prevalence-calibrated clinical probability.",
                "Rows from unrelaxed geometry are excluded unless --allow-unrelaxed is explicitly set.",
            ],
        },
        "intercept": round(float(clf.intercept_[0]), 8),
        "features": {
            name: {
                "weight_standardized": round(float(w), 8),
                "impute_median": round(float(med), 8),
                "scaler_mean": round(float(mu), 8),
                "scaler_scale": round(float(sd), 8),
                "univariate_in_sample_auc": univariate.get(name),
            }
            for name, w, med, mu, sd in zip(
                feature_names,
                clf.coef_[0],
                imputer.statistics_,
                scaler.mean_,
                scaler.scale_,
            )
        },
    }
    out_yaml.parent.mkdir(parents=True, exist_ok=True)
    out_yaml.write_text(yaml.safe_dump(payload, sort_keys=False, allow_unicode=True), encoding="utf-8")

    metrics = {
        **payload["meta"],
        "rows_after_geometry_filter": int(len(df)),
        "class_counts": {"pathogenic": int((y == 1).sum()), "benign": int((y == 0).sum())},
        "fold_metrics": fold_rows,
        "strata": strata,
        "youden": {
            "threshold": round(best_threshold, 6),
            "tpr": round(float(tpr[best_idx]), 4),
            "fpr": round(float(fpr[best_idx]), 4),
            "sensitivity": round(float(sensitivity), 4) if sensitivity is not None else None,
            "specificity": round(float(specificity), 4) if specificity is not None else None,
            "tp": tp, "fp": fp, "tn": tn, "fn": fn,
        },
        "univariate_in_sample_auc": univariate,
        "artifacts": {
            "plot": str(fig_path),
            "oof_predictions": str(oof_path),
            "weights_yaml": str(out_yaml),
        },
        "warnings": [
            "单特征 AUC 是全量样本内的描述性数值，不是分组泛化估计，不能直接与 OOF 多特征 AUC 比较。",
            "阈值在 OOF 上选出，存在轻微乐观偏倚；真实部署前需独立外部验证和阈值复核。",
            "数据集为致病/良性二分类，不含 VUS；本模型不是 VUS 临床分类器，不自动给出 ACMG/AMP 类别。",
            "研究用相对分数，不应直接映射 PP3/BP4 或用作临床概率。",
        ],
    }
    metrics_path = report_dir / "calibration_metrics.json"
    metrics_path.write_text(json.dumps(metrics, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"\nROC/PR/calibration 图: {fig_path}")
    print(f"OOF 预测: {oof_path}")
    print(f"校准权重: {out_yaml}")
    print(f"指标 JSON: {metrics_path}")
    print("\n=== 标准化 log-odds 权重 ===")
    for name, info in payload["features"].items():
        print(f"  {name:<22s} {info['weight_standardized']:+.4f}")
    return metrics


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--features", type=Path, default=Path("data/benchmark/features_matrix.csv"))
    parser.add_argument("--out-yaml", type=Path, default=Path("configs/calibrated_weights.yaml"))
    parser.add_argument("--report-dir", type=Path, default=Path("data/reports/calibration"))
    parser.add_argument("--n-splits", type=int, default=5)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--gate-threshold", type=float, default=DEFAULT_GATE)
    parser.add_argument("--allow-unrelaxed", action="store_true", help="仅探索：允许未弛豫特征参与拟合（导出评分的门控仍需弛豫）")
    parser.add_argument("--allowed-missing-fraction", type=float, default=0.5,
                        help="可选特征允许缺失的比例；高于此值则不纳入拟合")
    args = parser.parse_args(argv)
    try:
        evaluate_and_calibrate(
            args.features, args.out_yaml, args.report_dir,
            n_splits=args.n_splits, seed=args.seed, gate_threshold=args.gate_threshold,
            allow_unrelaxed=args.allow_unrelaxed,
            allowed_missing_fraction=args.allowed_missing_fraction,
        )
    except Exception as exc:
        print(f"ERROR: {type(exc).__name__}: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
