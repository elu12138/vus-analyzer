"""End-to-end orchestration: retrieve → map → build mutant → extract → score → report."""

from __future__ import annotations

import json
import logging
import platform as platform_module
import sys
import time
from dataclasses import dataclass, field
from datetime import datetime, timezone
from enum import Enum
from importlib import metadata as importlib_metadata
from pathlib import Path
from typing import Any, Callable, Optional

from vus_analyzer import __version__
from vus_analyzer.config import ThresholdConfig, load_thresholds
from vus_analyzer.errors import OptionalDependencyError, VusAnalyzerError
from vus_analyzer.features.mutagenesis import MutantModel, SidechainMutator
from vus_analyzer.features.static_geom import StaticFeatureExtractor
from vus_analyzer.mapping.alphafold import AlphaFoldFetcher, AlphaFoldModel
from vus_analyzer.mapping.aligner import StructureMapper
from vus_analyzer.reporting.generator import ReportGenerator
from vus_analyzer.retrieval.aggregator import VariantRetriever
from vus_analyzer.retrieval.client import CachedAPIClient
from vus_analyzer.schemas import (
    DynamicFeatureReport,
    MutationQuery,
    ScoreResult,
    StaticFeatureReport,
    VariantMetadata,
)
from vus_analyzer.scoring.rules import CalibratedStructureScorer

logger = logging.getLogger(__name__)
ProgressCallback = Callable[[str], None]


class MDMode(str, Enum):
    NONE = "none"       # mutant template only, no energy minimization; not score-eligible
    RELAX = "relax"     # local 8 Å restrained minimization (default safe static route)
    AUTO = "auto"       # local minimization + funnel decision for Tier 2 MD
    FULL = "full"       # request Tier 2 short explicit-solvent MD regardless of funnel


@dataclass
class PipelineOptions:
    work_dir: Path = Path("data")
    weights_yaml: Path | None = Path("configs/calibrated_weights.yaml")
    thresholds_path: Path | None = None
    md_mode: MDMode = MDMode.RELAX
    prod_ns: float = 5.0
    gray_zone: tuple[float, float] = (0.35, 0.65)
    generate_html: bool = True
    generate_report: bool = True
    # Optional extensibility hooks.  The default pipeline uses no external ddG predictor.
    ddg_predictor: Optional[Callable[[Any, MutationQuery], float | None]] = None
    md_runner: Optional[
        Callable[[MutationQuery, Any, StaticFeatureReport, Optional[ScoreResult], Path, float], DynamicFeatureReport]
    ] = None


@dataclass
class PipelineResult:
    metadata: VariantMetadata
    mapped: Any
    features: StaticFeatureReport
    score_result: ScoreResult | None = None
    dynamic_features: DynamicFeatureReport | None = None
    mut_structure_path: Path | None = None
    md_recommended: bool = False
    md_triggered: bool = False
    md_decision_reason: str = ""
    md_error: str | None = None
    report_path: Path | None = None
    summary_json_path: Path | None = None
    provenance: dict[str, Any] = field(default_factory=dict)
    variant_tag: str = ""


def _library_versions() -> dict[str, str | None]:
    versions: dict[str, str | None] = {}
    for package in ("biopython", "numpy", "scipy", "pydantic", "requests-cache", "openmm"):
        try:
            versions[package] = importlib_metadata.version(package)
        except importlib_metadata.PackageNotFoundError:
            versions[package] = None
    return versions


def _iso_now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


class VUSPipeline:
    """Research-only orchestrator with explicit artifacts and failure semantics."""

    def __init__(self, options: PipelineOptions | None = None) -> None:
        self.opt = options or PipelineOptions()
        self.opt.work_dir = Path(self.opt.work_dir)
        self.cfg: ThresholdConfig = load_thresholds(self.opt.thresholds_path)
        self.opt.work_dir.mkdir(parents=True, exist_ok=True)
        self.cache_dir = self.opt.work_dir / "cache"
        self.structures_dir = self.opt.work_dir / "structures"
        self.reports_dir = self.opt.work_dir / "reports"
        self.client = CachedAPIClient(cache_dir=self.cache_dir)
        self.retriever = VariantRetriever(self.client)
        self.af_fetcher = AlphaFoldFetcher(self.client, struct_dir=self.structures_dir / "alphafold")
        self.mapper = StructureMapper()
        self.extractor = StaticFeatureExtractor(self.cfg.geometry)
        self.mutator = SidechainMutator(self.cfg.relaxation)
        self.reporter = ReportGenerator()
        self.scorer: CalibratedStructureScorer | None = None
        if self.opt.weights_yaml is not None and Path(self.opt.weights_yaml).is_file():
            self.scorer = CalibratedStructureScorer(self.opt.weights_yaml, self.cfg)

    def resolve(self, spec: str) -> MutationQuery:
        return self.retriever.resolve_input(spec)

    def _load_af_model(self, metadata: VariantMetadata) -> AlphaFoldModel:
        return self.af_fetcher.fetch(
            metadata.uniprot_id,
            target_pos=metadata.query.pos,
            expected_length=len(metadata.canonical_seq),
        )

    def _choose_chain(self, model: AlphaFoldModel) -> str:
        chains = self.mapper.list_chains(model.cif_path)
        if not chains:
            raise VusAnalyzerError(f"AlphaFold 模型 {model.cif_path.name} 没有蛋白链")
        if "A" in chains:
            return "A"
        if len(chains) == 1:
            return chains[0]
        raise VusAnalyzerError(
            f"AlphaFold 模型 {model.entry_id} 含多条链 {chains}，无法自动确定唯一目标链"
        )

    def _should_trigger_tier2_md(
        self,
        features: StaticFeatureReport,
        score_result: ScoreResult | None,
    ) -> tuple[bool, str]:
        """Return whether a Tier 2 short explicit-solvent MD run is justified."""
        if self.opt.md_mode == MDMode.FULL:
            return True, f"用户显式指定 --md-mode full，请求 {self.opt.prod_ns:g} ns Tier 2 显式溶剂 MD"
        if self.opt.md_mode in {MDMode.NONE, MDMode.RELAX}:
            return False, f"当前模式 {self.opt.md_mode.value} 不触发 Tier 2 显式溶剂 MD"
        if not features.confidence_available or features.low_confidence_flag:
            return False, "位点 pLDDT 门控未通过：无序/低置信区不做显式溶剂 MD 复核"
        if not features.geometry_relaxed:
            return False, "局部几何未弛豫：AUTO 不把未弛豫伪影当作 MD 触发证据"
        low, high = self.opt.gray_zone
        if score_result is not None and score_result.gate_passed and score_result.structural_risk_score is not None:
            probability = float(score_result.structural_risk_score)
            if low <= probability <= high:
                return True, (
                    f"AUTO：校准结构扰动分数 {probability:.3f} 落入预设灰区 [{low:.2f}, {high:.2f}]，"
                    "建议用 Tier 2 显式溶剂短时 MD 检查静态快照是否被局部弛豫或时间平均削弱。"
                )
            return False, (
                f"AUTO：结构扰动分数 {probability:.3f} 不在灰区 [{low:.2f}, {high:.2f}]，无额外 MD 触发条件"
            )
        if features.hbond_delta <= -2 and features.clash_count == 0:
            return True, "AUTO：未加载校准权重，但静态氢键净损失≥2且无位阻，存在机制疑点，建议 MD 复核"
        return False, "AUTO：未加载校准权重或分数在灰区外，且无其他 MD 触发条件"

    def _run_tier2(
        self,
        query: MutationQuery,
        mapped: Any,
        features: StaticFeatureReport,
        score_result: ScoreResult | None,
        md_dir: Path,
    ) -> DynamicFeatureReport:
        if self.opt.md_runner is not None:
            return self.opt.md_runner(query, mapped, features, score_result, md_dir, self.opt.prod_ns)
        # The bridge is imported lazily so static analysis never requires MD deps.
        from vus_analyzer.md_bridge.prep import run_tier2_md

        return run_tier2_md(
            query=query,
            mapped=mapped,
            features=features,
            md_dir=md_dir,
            prod_ns=self.opt.prod_ns,
            thresholds=self.cfg,
        )

    @staticmethod
    def _add_functional_site_tags(metadata: VariantMetadata, features: StaticFeatureReport) -> None:
        for site in metadata.functional_sites:
            if not site.covers(metadata.query.pos):
                continue
            if site.type not in {"Active site", "Binding site", "Disulfide bond", "Site"}:
                continue
            ligand = f"（配体 {site.ligand}）" if site.ligand else ""
            detail = f"：{site.description}" if site.description else ""
            tag = f"位点落在 UniProt {site.type} 注释内{ligand}{detail}"
            if tag not in features.evidence_tags:
                features.evidence_tags.append(tag)

    def run(self, query: MutationQuery | str, on_stage: ProgressCallback | None = None) -> PipelineResult:
        def notify(message: str) -> None:
            logger.info(message)
            if on_stage:
                on_stage(message)

        started_wall = _iso_now()
        started = time.perf_counter()
        if isinstance(query, str):
            query = self.resolve(query)
        tag = query.tag
        warnings: list[str] = []

        # 1. Data retrieval and canonical validation
        notify(f"[1/6] 跨库检索与 canonical 校验：{query.label}")
        metadata = self.retriever.retrieve(query)
        warnings.extend(metadata.retrieval_warnings)

        # 2. AlphaFold model + sequence/structure mapping with WT circuit breaker
        notify(f"[2/6] 拉取 AlphaFold 模型（{metadata.uniprot_id}）并执行序列比对/残基映射")
        af_model = self._load_af_model(metadata)
        chain_id = self._choose_chain(af_model)
        mapped = self.mapper.map_residue(
            metadata,
            af_model.cif_path,
            af_model.pae_path,
            chain_id=chain_id,
            source="AlphaFoldDB",
            structure_version=f"{af_model.entry_id} · v{af_model.version}",
            source_url=af_model.source_url,
        )

        # 3. Real mutant construction + static features
        relax = self.opt.md_mode in {MDMode.RELAX, MDMode.AUTO, MDMode.FULL}
        if relax:
            notify("[3/6] 构建真实突变体并做 8 Å 局部约束能量最小化（OpenMM/OBC2）")
        else:
            notify("[3/6] 构建真实突变体模板（快速模式，不做能量最小化）并提取静态特征")
        mut_model: MutantModel = self.mutator.build(
            mapped, query, self.structures_dir / "prepared", relax=relax
        )
        warnings.extend(mut_model.warnings)
        ddg_value: float | None = None
        ddg_method: str | None = None
        if self.opt.ddg_predictor is not None:
            try:
                ddg_value = self.opt.ddg_predictor(mapped, query)
                ddg_method = "external_user_supplied_predictor" if ddg_value is not None else None
            except Exception as exc:
                warnings.append(f"外部 ΔΔG 预测器失败，已保留 N/A 并继续：{exc}")
        features = self.extractor.extract(
            mapped,
            query,
            mut_model.mutant_path,
            wt_prepared_path=mut_model.wt_prepared_path,
            ddg_value=ddg_value,
            ddg_method=ddg_method,
            geometry_relaxed=mut_model.relaxed,
            mutagenesis_method=mut_model.method,
            canonical_length=len(metadata.canonical_seq),
            relax_stats=mut_model.relax_stats,
        )
        features.warnings = list(dict.fromkeys(warnings + features.warnings))
        self._add_functional_site_tags(metadata, features)

        # 4. Calibrated, gated research score (optional if no weights have been trained)
        score_result: ScoreResult | None = None
        if self.scorer is not None:
            notify("[4/6] 应用 pLDDT/几何门控与 ClinVar 校准结构评分")
            score_result = self.scorer.score(features)
            if score_result.gate_passed and score_result.structural_risk_score is not None:
                features.evidence_tags.append(
                    "校准结构扰动分数 "
                    f"{score_result.structural_risk_score:.3f}（研究用，阈值 {score_result.threshold:.3f}；"
                    f"{score_result.risk_tier}）"
                )
            else:
                features.evidence_tags.append(
                    f"校准结构分数未输出：{score_result.gate_reason}"
                )
        else:
            notify("[4/6] 未找到校准权重：跳过校准评分（不伪造风险概率）")
            features.warnings.append(
                f"未找到校准权重 {self.opt.weights_yaml}；仅输出原始特征与规则标签，未计算结构风险概率。"
            )

        # 5. Optional Tier 2 MD funnel
        md_recommended, md_reason = self._should_trigger_tier2_md(features, score_result)
        dynamic_features: DynamicFeatureReport | None = None
        md_executed = False
        md_error: str | None = None
        if md_recommended:
            notify(f"[5/6] {md_reason}")
            try:
                dynamic_features = self._run_tier2(
                    query, mapped, features, score_result, self.opt.work_dir / "md_runs" / tag
                )
                md_executed = True
            except OptionalDependencyError as exc:
                md_error = str(exc)
                if self.opt.md_mode == MDMode.FULL:
                    raise
                md_reason += f"；Tier 2 未执行：{exc}"
                warnings.append(f"Tier 2 MD 未执行（AUTO 仅保留建议）：{exc}")
                features.warnings.append(f"Tier 2 MD 未执行：{exc}")
            except Exception as exc:
                if self.opt.md_mode == MDMode.FULL:
                    raise
                md_error = f"{type(exc).__name__}: {exc}"
                md_reason += f"；Tier 2 执行失败，未用于报告：{md_error}"
                warnings.append(f"Tier 2 MD 执行失败（未伪造动态结果）：{md_error}")
                features.warnings.append(f"Tier 2 MD 执行失败：{md_error}")
        else:
            notify(f"[5/6] 跳过 Tier 2：{md_reason}")

        duration_before_report = round(time.perf_counter() - started, 3)
        provenance: dict[str, Any] = {
            "tool_version": __version__,
            "started_at": started_wall,
            "duration_seconds": duration_before_report,
            "python": sys.version.split()[0],
            "platform": platform_module.system(),
            "libraries": _library_versions(),
            "options": {
                "md_mode": self.opt.md_mode.value,
                "prod_ns": self.opt.prod_ns,
                "gray_zone": list(self.opt.gray_zone),
                "weights_yaml": str(self.opt.weights_yaml) if self.opt.weights_yaml else None,
                "calibrated_scorer_loaded": self.scorer is not None,
                "thresholds_path": str(self.opt.thresholds_path) if self.opt.thresholds_path else None,
                "thresholds": self.cfg.model_dump(),
            },
            "af_model": af_model.to_dict(),
            "mutagenesis": {
                "method": mut_model.method,
                "geometry_quality": mut_model.geometry_quality,
                "relaxed": mut_model.relaxed,
                "mutant_path": str(mut_model.mutant_path),
                "wt_prepared_path": str(mut_model.wt_prepared_path),
                "template_path": str(mut_model.template_path) if mut_model.template_path else None,
                "relax_stats": mut_model.relax_stats,
            },
            "warnings": list(dict.fromkeys(warnings + features.warnings)),
        }

        # 6. Persist JSON and HTML
        self.reports_dir.mkdir(parents=True, exist_ok=True)
        summary_json_path = self.reports_dir / f"{tag}_summary.json"
        report_path: Path | None = None
        if self.opt.generate_html and self.opt.generate_report:
            notify("[6/6] 渲染离线 3Dmol.js 交互式科研参考报告")
            report_path = self.reporter.generate(
                metadata=metadata,
                mapped=mapped,
                features=features,
                output_path=self.reports_dir / f"{tag}_report.html",
                score_result=score_result,
                dynamic_features=dynamic_features,
                provenance=provenance,
            )
        duration = round(time.perf_counter() - started, 3)
        provenance["duration_seconds"] = duration
        provenance["warnings"] = list(dict.fromkeys(provenance["warnings"]))
        summary_payload: dict[str, Any] = {
            "schema_version": __version__,
            "generated_at": _iso_now(),
            "tool": {"name": "vus-analyzer", "version": __version__},
            "input": query.model_dump(mode="json"),
            "metadata": metadata.model_dump(mode="json"),
            "mapped": mapped.model_dump(mode="json"),
            "static_features": features.model_dump(mode="json"),
            "calibrated_score": score_result.model_dump(mode="json") if score_result else None,
            "md_decision": {
                "mode": self.opt.md_mode.value,
                "recommended": md_recommended,
                "executed": md_executed,
                "reason": md_reason,
                "error": md_error,
            },
            "dynamic_features": (
                dynamic_features.model_dump(mode="json") if dynamic_features else None
            ),
            "artifacts": {
                "report_html": str(report_path) if report_path else None,
                "summary_json": str(summary_json_path),
            },
            "provenance": provenance,
        }
        summary_json_path.write_text(
            json.dumps(summary_payload, ensure_ascii=False, indent=2, default=str),
            encoding="utf-8",
        )
        return PipelineResult(
            metadata=metadata,
            mapped=mapped,
            features=features,
            score_result=score_result,
            dynamic_features=dynamic_features,
            mut_structure_path=mut_model.mutant_path,
            md_recommended=md_recommended,
            md_triggered=md_executed,
            md_decision_reason=md_reason,
            md_error=md_error,
            report_path=report_path,
            summary_json_path=summary_json_path,
            provenance=provenance,
            variant_tag=tag,
        )

