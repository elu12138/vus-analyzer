from __future__ import annotations

import gzip
import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import yaml

from vus_analyzer.schemas import StaticFeatureReport
from vus_analyzer.scoring.rules import CalibratedStructureScorer


def _load_script(root: Path, filename: str):
    path = root / "scripts" / filename
    spec = importlib.util.spec_from_file_location(path.stem, path)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="session")
def calibration_module(project_root):
    return _load_script(project_root, "calibrate_weights.py")


@pytest.fixture(scope="session")
def benchmark_module(project_root):
    return _load_script(project_root, "build_clinvar_benchmark.py")


def _synthetic_features(seed: int = 7, n: int = 240) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    genes = [f"GENE{i:02d}" for i in range(40)]
    g = rng.choice(genes, n)
    plddt = np.clip(rng.normal(78, 16, n), 30, 99)
    rsa = np.clip(rng.beta(2, 2, n) * 0.8 + 0.02, 0.01, 0.95)
    clash = rng.poisson(np.clip((80 - plddt) / 20, 0.2, 2.5) * (0.5 + rsa))
    overlap = np.where(clash > 0, rng.uniform(0.4, 1.8, n), 0)
    loss = rng.poisson(np.clip((rsa + 0.2) * 1.2, 0, 4))
    ddg = np.where(rng.random(n) < 0.68, rng.normal(0.6 + rsa * 2, 1.1, n), np.nan)
    logit = (
        -1.0 + 2.2 * (80 - plddt) / 20 + 0.8 * clash + 0.7 * overlap
        + 0.6 * loss + 0.3 * np.nan_to_num(ddg) + (1 - rsa)
        + rng.normal(0, 0.7, n)
    )
    y = (rng.random(n) < 1 / (1 + np.exp(-logit))).astype(int)
    return pd.DataFrame(
        {
            "gene": g, "wt_aa": "A", "pos": np.arange(2, n + 2), "mut_aa": "V",
            "label": y, "plddt_target": plddt,
            "plddt_local_mean": plddt + rng.normal(0, 2, n),
            "rsa": rsa, "clash_count": clash, "max_clash_overlap": overlap,
            "hbond_delta": -loss, "ddg_kcal_mol": ddg,
            "geometry_relaxed": True, "mutation_applied": True,
        }
    )


def test_calibration_runs_end_to_end_and_exports_portable_weights(calibration_module, tmp_path):
    frame = _synthetic_features()
    csv = tmp_path / "features.csv"
    frame.to_csv(csv, index=False)
    yaml_path = tmp_path / "weights.yaml"
    report_dir = tmp_path / "calibration"
    metrics = calibration_module.evaluate_and_calibrate(
        csv, yaml_path, report_dir, n_splits=4, seed=7
    )
    assert metrics["oof_roc_auc"] > 0.65
    assert metrics["unique_genes"] == frame["gene"].nunique()
    assert metrics["fold_metrics"] and len(metrics["fold_metrics"]) == 4
    for fold in metrics["fold_metrics"]:
        assert fold["train_genes"] > 0 and fold["validation_genes"] > 0
    assert (report_dir / "calibration_benchmark.png").is_file()
    assert (report_dir / "calibration_oof_predictions.csv").is_file()
    assert (report_dir / "calibration_metrics.json").is_file()
    assert json.loads((report_dir / "calibration_metrics.json").read_text(encoding="utf-8"))["oof_roc_auc"] == metrics["oof_roc_auc"]
    payload = yaml.safe_load(yaml_path.read_text(encoding="utf-8"))
    assert payload["meta"]["oof_roc_auc"] == metrics["oof_roc_auc"]
    assert "log_clash_count" in payload["features"]
    assert "ddg_gated" in payload["features"]
    assert len(payload["meta"]["feature_names"]) == len(payload["features"])

    scorer = CalibratedStructureScorer(yaml_path)
    report = StaticFeatureReport(
        plddt_target=90, plddt_local_mean=88, confidence_available=True,
        low_confidence_flag=False, rsa=0.1, rsa_class="buried",
        clash_count=2, wt_clash_count=0, clash_delta=2, max_clash_overlap=1.0,
        hbond_wt_count=2, hbond_mut_count=1, hbond_delta=-1,
        ddg_kcal_mol=1.0, geometry_relaxed=True,
    )
    result = scorer.score(report)
    assert result.gate_passed is True
    assert result.structural_risk_score is not None
    assert 0.0 <= result.structural_risk_score <= 1.0


def test_calibration_rejects_missing_geometry_gate_or_nonrelaxed(calibration_module, tmp_path):
    frame = _synthetic_features(n=120)
    frame["geometry_relaxed"] = False
    csv = tmp_path / "unrelaxed.csv"
    frame.to_csv(csv, index=False)
    with pytest.raises(ValueError, match="弛豫|geometry"):
        calibration_module.evaluate_and_calibrate(csv, tmp_path / "w.yaml", tmp_path / "r", n_splits=3)

    frame2 = _synthetic_features(n=120).drop(columns=["geometry_relaxed"])
    csv2 = tmp_path / "missing_relaxed.csv"
    frame2.to_csv(csv2, index=False)
    with pytest.raises(ValueError, match="geometry_relaxed"):
        calibration_module.evaluate_and_calibrate(csv2, tmp_path / "w2.yaml", tmp_path / "r2", n_splits=3)


def test_calibration_rejects_single_class_and_missing_columns(calibration_module, tmp_path):
    frame = _synthetic_features(n=80)
    frame["label"] = 0
    csv = tmp_path / "single_class.csv"
    frame.to_csv(csv, index=False)
    with pytest.raises(ValueError, match="同时包含"):
        calibration_module.evaluate_and_calibrate(csv, tmp_path / "w.yaml", tmp_path / "r", n_splits=3)
    csv2 = tmp_path / "missing.csv"
    frame.drop(columns=["plddt_target"]).to_csv(csv2, index=False)
    with pytest.raises(ValueError, match="缺少必要列"):
        calibration_module.evaluate_and_calibrate(csv2, tmp_path / "w2.yaml", tmp_path / "r2", n_splits=3)


def _write_synthetic_clinvar(path: Path) -> None:
    columns = [
        "#AlleleID", "Type", "Name", "GeneID", "GeneSymbol", "HGNC_ID", "ClinicalSignificance",
        "ClinSigSimple", "LastEvaluated", "RS# (dbSNP)", "nsv/esv (dbVar)", "RCVaccession",
        "PhenotypeIDS", "PhenotypeList", "Origin", "OriginSimple", "Assembly", "ChromosomeAccession",
        "Chromosome", "Start", "Stop", "ReferenceAllele", "AlternateAllele", "Cytogenetic",
        "ReviewStatus", "NumberSubmitters", "Guidelines", "TestedInGTR", "OtherIDs",
        "SubmitterCategories", "VariationID", "PositionVCF", "ReferenceAlleleVCF", "AlternateAlleleVCF",
    ]
    rows = []
    variation_id = 1000

    def make_row(gene: str, pos: int, label_text: str, review: str, assembly: str, *, benign: bool, vid=None):
        nonlocal variation_id
        variation_id += 1
        vid = vid or variation_id
        return {
            "#AlleleID": vid, "Type": "single nucleotide variant",
            "Name": f"NM_000001.1({gene}):c.1A>G (p.Ala{pos}Val)", "GeneID": 1, "GeneSymbol": gene,
            "HGNC_ID": "HGNC:1", "ClinicalSignificance": label_text, "ClinSigSimple": 0 if benign else 1,
            "LastEvaluated": "Jan 01, 2025", "RS# (dbSNP)": 1, "nsv/esv (dbVar)": "-",
            "RCVaccession": "RCV000000001", "PhenotypeIDS": "MedGen:C001", "PhenotypeList": "test condition",
            "Origin": "germline", "OriginSimple": "germline", "Assembly": assembly,
            "ChromosomeAccession": "NC_000001.11", "Chromosome": "1", "Start": pos, "Stop": pos,
            "ReferenceAllele": "A", "AlternateAllele": "G", "Cytogenetic": "1p1",
            "ReviewStatus": review, "NumberSubmitters": 3, "Guidelines": "-", "TestedInGTR": "N",
            "OtherIDs": "-", "SubmitterCategories": "3", "VariationID": vid, "PositionVCF": pos,
            "ReferenceAlleleVCF": "A", "AlternateAlleleVCF": "G",
        }

    for i in range(12):
        gene = f"GENE{i % 4 + 1}"
        label_text = "Pathogenic" if i % 3 else "Likely pathogenic"
        rows.append(make_row(gene, 10 + i, label_text, "reviewed by expert panel", "GRCh38", benign=False))
    for i in range(12):
        gene = f"GENE{i % 4 + 1}"
        label_text = "Benign" if i % 3 else "Likely benign"
        rows.append(make_row(gene, 110 + i, label_text, "criteria provided, multiple submitters, no conflicts", "GRCh38", benign=True))
    # GRCh37 duplicate of a valid variant must not survive.
    rows.append(make_row("GENE1", 10, "Pathogenic", "reviewed by expert panel", "GRCh37", benign=False))
    # One-star record must be excluded.
    rows.append(make_row("GENE9", 500, "Pathogenic", "criteria provided, single submitter", "GRCh38", benign=False))
    # Protein-level conflict: same GENE1 Ala900Val both path and benign, both otherwise valid.
    rows.append(make_row("GENE1", 900, "Pathogenic", "reviewed by expert panel", "GRCh38", benign=False))
    rows.append(make_row("GENE1", 900, "Benign", "reviewed by expert panel", "GRCh38", benign=True))
    frame = pd.DataFrame(rows, columns=columns)
    with gzip.open(path, "wt", encoding="utf-8", newline="") as handle:
        frame.to_csv(handle, sep="\t", index=False)


def test_clinvar_benchmark_filters_and_is_gene_capped(benchmark_module, tmp_path):
    clinvar = tmp_path / "variant_summary.txt.gz"
    _write_synthetic_clinvar(clinvar)
    out = tmp_path / "bench.csv"
    bench = benchmark_module.build_benchmark(
        clinvar, out, max_per_gene_per_class=5, total_per_class=10, seed=42, chunksize=7
    )
    assert len(bench) == 20
    assert bench["label"].value_counts().to_dict() == {1: 10, 0: 10}
    assert out.is_file() and len(pd.read_csv(out)) == 20
    assert bench["gene"].nunique() >= 2
    # All outputs are GRCh38/germline/high-confidence because filters ran before output columns.
    assert not bench["ClinicalSignificance"].str.contains("Uncertain|Conflicting", case=False, regex=True).any()
    # Exact protein-level conflict was dropped before sampling.
    assert not ((bench["gene"] == "GENE1") & (bench["pos"] == 900)).any()
    # Per-gene/per-class cap applies before balancing.
    capped = bench.groupby(["gene", "label"]).size()
    assert (capped <= 5).all()
    meta = json.loads(out.with_name(out.stem + "_metadata.json").read_text(encoding="utf-8"))
    assert meta["rows_output"] == 20 and meta["unique_genes"] == bench["gene"].nunique()
    assert meta["filters"]["protein_level_conflicts_dropped"] >= 1


def test_clinvar_benchmark_rejects_missing_file(benchmark_module, tmp_path):
    with pytest.raises(Exception, match="不存在"):
        benchmark_module.build_benchmark(tmp_path / "missing.gz", tmp_path / "out.csv")
