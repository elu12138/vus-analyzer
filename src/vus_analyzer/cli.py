"""Typer command line entry point."""

from __future__ import annotations

from pathlib import Path
from typing import Optional

import typer
from rich.console import Console
from rich.panel import Panel
from rich.table import Table

from vus_analyzer import __version__
from vus_analyzer.batch import run_batch
from vus_analyzer.errors import VusAnalyzerError
from vus_analyzer.parsing import parse_gene_mutation
from vus_analyzer.pipeline import MDMode, PipelineOptions, VUSPipeline

app = typer.Typer(
    name="vus-analyze",
    help="VUS 结构证据工作台：跨库检索 → 序列/结构映射 → 突变建模 → 特征 → 门控评分 → 离线 HTML 报告（仅供科研）。",
    add_completion=False,
    no_args_is_help=True,
)
console = Console()


def _version_callback(value: bool) -> None:
    if value:
        console.print(f"vus-analyzer {__version__}")
        raise typer.Exit()


@app.callback()
def _root(
    version: bool = typer.Option(
        False, "--version", callback=_version_callback, is_eager=True, help="显示版本"
    ),
) -> None:
    """VUS 结构证据工作台命令组。"""


def _format_optional(value: object, spec: str = ".2f", suffix: str = "") -> str:
    if value is None:
        return "N/A"
    try:
        return format(value, spec) + suffix
    except (TypeError, ValueError):
        return str(value) + suffix


@app.command("analyze")
def analyze_variant(
    gene: Optional[str] = typer.Argument(None, help="官方基因符号，例如 TP53；与 MUTATION 成对使用"),
    mutation: Optional[str] = typer.Argument(None, help="蛋白错义写法，例如 R175H、p.R175H、p.Arg175His"),
    variant: Optional[str] = typer.Option(
        None, "--variant", help="单字符串输入：'TP53 R175H'、rsID 或 MANE 转录本 c.HGVS"
    ),
    rsid: Optional[str] = typer.Option(None, "--rsid", help="dbSNP rsID（多条映射时平台会拒绝猜选）"),
    hgvs: Optional[str] = typer.Option(None, "--hgvs", help="转录本 c.HGVS，例如 NM_000546.6:c.524G>A"),
    md_mode: MDMode = typer.Option(
        MDMode.RELAX,
        "--md-mode",
        "-m",
        case_sensitive=False,
        help="relax=局部约束最小化（默认、推荐）| none=未弛豫快速模板 | auto=局部最小化+灰区MD漏斗 | full=强制Tier2 MD",
    ),
    prod_ns: float = typer.Option(5.0, "--prod-ns", min=0.001, max=1000.0, help="Tier 2 MD 生产模拟时长 (ns)"),
    work_dir: Path = typer.Option(Path("data"), "--work-dir", "-w", help="缓存、结构、报告工作目录"),
    weights_yaml: Optional[Path] = typer.Option(
        Path("configs/calibrated_weights.yaml"),
        "--weights",
        help="已校准的权重 YAML；不存在则跳过概率评分而不伪造",
    ),
    thresholds: Optional[Path] = typer.Option(None, "--thresholds", help="阈值 YAML（默认 configs/thresholds.yaml）"),
    pdb_id: Optional[str] = typer.Option(
        None,
        "--pdb-id",
        help="可选：调用 RCSB PDB + PDBe SIFTS 做实验结构交叉校验，例如 2OCJ",
    ),
    no_html: bool = typer.Option(False, "--no-html", help="仅写 JSON 摘要，不生成交互式 HTML 报告"),
    verbose: bool = typer.Option(False, "--verbose", "-v", help="显示堆栈（调试）"),
) -> None:
    """对单个错义变异执行端到端科研分析并生成离线交互式 HTML 报告。"""
    option_forms = int(variant is not None) + int(rsid is not None) + int(hgvs is not None)
    positional_given = gene is not None or mutation is not None
    if option_forms > 1 or option_forms + int(positional_given) > 1:
        raise typer.BadParameter(
            "请仅提供一种输入形式：'GENE MUTATION'（或单个 --variant 字符串）、--rsid 或 --hgvs"
        )
    if not positional_given and option_forms == 0:
        raise typer.BadParameter("请输入变异，例如: vus-analyze analyze TP53 R175H")
    if variant is not None:
        spec = variant
    elif rsid is not None:
        spec = rsid
    elif hgvs is not None:
        spec = hgvs
    elif mutation is None:
        # Convenience: `analyze rs28934578`, `analyze NM_...:c...` or a single
        # quoted "TP53 R175H" argument are all accepted and normalized downstream.
        assert gene is not None
        spec = gene
    else:
        assert gene is not None and mutation is not None
        # Parse before constructing the pipeline so malformed notation fails before network.
        parse_gene_mutation(gene, mutation)
        spec = f"{gene} {mutation}"

    options = PipelineOptions(
        work_dir=work_dir,
        weights_yaml=weights_yaml,
        thresholds_path=thresholds,
        md_mode=md_mode,
        prod_ns=prod_ns,
        generate_html=not no_html,
        pdb_id=pdb_id,
    )
    try:
        pipeline = VUSPipeline(options)
        with console.status("[bold cyan]正在准备分析...") as status:
            result = pipeline.run(spec, on_stage=lambda message: status.update(f"[bold cyan]{message}"))
    except KeyboardInterrupt:
        console.print("\n[yellow]已中断；下次运行会复用 SQLite 缓存。[/yellow]")
        raise typer.Exit(code=130)
    except VusAnalyzerError as exc:
        console.print(Panel(f"[bold red]{type(exc).__name__}[/bold red]\n{exc}", title="分析中止", border_style="red"))
        if verbose:
            raise
        raise typer.Exit(code=1)
    except Exception as exc:
        console.print(Panel(f"[bold red]{type(exc).__name__}[/bold red]\n{exc}", title="未预期错误", border_style="red"))
        if verbose:
            raise
        console.print("[dim]使用 --verbose 查看堆栈。[/dim]")
        raise typer.Exit(code=2)

    m, f = result.metadata, result.features
    table = Table(title=f"VUS 结构证据摘要 — {m.query.label}", show_lines=False)
    table.add_column("指标", style="bold", no_wrap=True)
    table.add_column("结果", overflow="fold")
    table.add_row("UniProt / 映射", f"{m.uniprot_id} · {result.mapped.source} v{result.mapped.structure_version or '?'} · Chain {result.mapped.chain_id}:{result.mapped.mapped_res_seq}")
    table.add_row("WT 熔断校验", f"{result.mapped.wt_aa_in_canonical}{m.query.pos} = {result.mapped.wt_aa_in_structure} ✓ · 一致度 {result.mapped.alignment_identity:.1%}")
    if result.pdb_crosscheck:
        pc = result.pdb_crosscheck
        resolution = f" · {pc.resolution_angstrom:.2f} Å" if pc.resolution_angstrom is not None else ""
        table.add_row(
            "PDB 交叉校验",
            f"PDB {pc.pdb_id} · {pc.method or '结构'}{resolution} · Chain {pc.chain_id}:{pc.mapped_res_seq} · "
            f"WT {pc.wt_aa_in_structure} ✓ · 一致度 {pc.alignment_identity:.1%}",
        )
    stars = f" {'★' * m.clinvar_review_stars}{'☆' * (4 - m.clinvar_review_stars)}" if m.clinvar_review_stars is not None else ""
    table.add_row("ClinVar 注释", f"{m.clinvar_significance or '未检索到精确匹配（不代表良性）'}{stars}" + (f" · {m.clinvar_review_status}" if m.clinvar_review_status else ""))
    if f.plddt_target is not None:
        table.add_row("pLDDT / 门控", f"{f.plddt_target:.1f}（5Å均值 {f.plddt_local_mean:.1f}）· {'低置信度降级' if f.low_confidence_flag else '通过'}")
    else:
        table.add_row("pLDDT / 门控", "N/A（无 pLDDT）")
    table.add_row("RSA", f"{_format_optional(f.rsa)} · {f.rsa_class or 'N/A'}")
    table.add_row("位阻冲突（Mut vs WT）", f"{f.clash_count} 对 vs {f.wt_clash_count} 对（Δ {f.clash_delta:+d}；最大重叠 {f.max_clash_overlap:.2f} Å）")
    table.add_row("局部氢键", f"WT {f.hbond_wt_count} → Mut {f.hbond_mut_count}（Δ {f.hbond_delta:+d}）· {f.hbond_method}")
    table.add_row("盐桥 / PAE", f"盐桥 Δ {f.salt_bridge_delta:+d} · PAE 远端接触 {f.pae_interface_contact_count if f.pae_interface_contact_count is not None else 'N/A'}")
    table.add_row("突变建模", f"{'局部弛豫' if f.geometry_relaxed else '未弛豫模板'} · {f.observed_mutant_res_name or 'N/A'}")
    if result.score_result:
        sr = result.score_result
        if sr.gate_passed and sr.structural_risk_score is not None:
            table.add_row("校准结构扰动分数", f"{sr.structural_risk_score:.3f}（阈值 {sr.threshold:.3f}）· {sr.risk_tier}")
        else:
            table.add_row("校准结构扰动分数", f"未输出 · {sr.gate_reason}")
    else:
        table.add_row("校准结构扰动分数", "未加载权重 · 未输出概率")
    table.add_row("Tier 2 短时 MD", f"{'已执行' if result.md_triggered else ('建议但未执行' if result.md_recommended else '未触发')} · {result.md_decision_reason}")
    console.print(table)
    for warning in list(dict.fromkeys(f.warnings + m.retrieval_warnings))[:8]:
        console.print(f"[yellow]提示：[/yellow]{warning}")
    console.print(f"[green]JSON 摘要：[/green]{result.summary_json_path}")
    if result.report_path:
        console.print(f"[green]交互式 HTML 报告：[/green]{result.report_path}")
    console.print("[dim]仅供科研参考；本工具不提供临床诊断、治疗建议或 ACMG/AMP 自动分类。[/dim]")


@app.command("batch")
def batch_extract(
    input_csv: Path = typer.Argument(..., help="包含 gene,wt_aa,pos,mut_aa[,label] 的 CSV"),
    output_csv: Path = typer.Option(Path("data/benchmark/features_matrix.csv"), "--out", "-o", help="特征矩阵输出路径"),
    md_mode: MDMode = typer.Option(MDMode.RELAX, "--md-mode", "-m", help="批量建议 relax 或 none（均不生成报告）"),
    work_dir: Path = typer.Option(Path("data"), "--work-dir", "-w"),
    thresholds: Optional[Path] = typer.Option(None, "--thresholds"),
    limit: Optional[int] = typer.Option(None, "--limit", help="仅处理前 N 条样本"),
    fail_fast: bool = typer.Option(False, "--fail-fast", help="遇到第一条错误立即终止（默认隔离并继续）"),
) -> None:
    """批量提取真实突变体静态特征矩阵；逐行记录失败，不把失败样本伪装成正常行。"""
    def progress(index: int, total: int, query: object, status: str) -> None:
        icon = "✓" if status == "ok" else "!"
        color = "green" if status == "ok" else "yellow"
        label = query.label if query is not None else "?"
        console.print(f"[{color}]{icon} [{index}/{total}] {label}[/{color}] {'' if status == 'ok' else status}")

    try:
        summary = run_batch(
            input_csv,
            output_csv,
            md_mode=md_mode,
            work_dir=work_dir,
            thresholds_path=thresholds,
            limit=limit,
            fail_fast=fail_fast,
            progress=progress,
        )
    except VusAnalyzerError as exc:
        console.print(Panel(f"[bold red]{type(exc).__name__}[/bold red]\n{exc}", title="批量处理中止", border_style="red"))
        raise typer.Exit(code=1)
    console.print(f"[bold green]批量完成：成功 {summary.succeeded} 条，跳过 {summary.skipped} 条，共 {summary.total} 条[/bold green]")
    console.print(f"特征矩阵：{summary.output_csv}")
    console.print(f"错误明细：{summary.errors_csv}")


@app.command("version")
def version_command() -> None:
    """显示版本。"""
    console.print(f"vus-analyzer {__version__}")


if __name__ == "__main__":
    app()
