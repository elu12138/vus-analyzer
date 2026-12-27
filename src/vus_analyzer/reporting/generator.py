"""Render a self-contained HTML report with an embedded 3Dmol viewer."""

from __future__ import annotations

import io
import json
import re
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from Bio.PDB import PDBIO
from jinja2 import Environment, FileSystemLoader, select_autoescape

from vus_analyzer import __version__
from vus_analyzer.errors import VusAnalyzerError
from vus_analyzer.features.static_geom import BACKBONE_ATOMS
from vus_analyzer.mapping.aligner import StructureMapper
from vus_analyzer.schemas import (
    DynamicFeatureReport,
    MappedStructure,
    PdbCrossCheck,
    ScoreResult,
    StaticFeatureReport,
    VariantMetadata,
)

FEATURE_LABELS = {
    "plddt_target": "目标位点 pLDDT",
    "plddt_local_mean": "5 Å 邻域平均 pLDDT",
    "log_clash_count": "位阻数量 log(1+clash)",
    "max_clash_overlap": "最大位阻重叠",
    "hbond_loss": "氢键净损失数",
    "ddg_gated": "门控 ΔΔG",
    "buriedness": "包埋度 (1−RSA)",
}


class ReportGenerator:
    """Create a single-file HTML report with no runtime network dependency."""

    def __init__(
        self,
        template_dir: Path | str | None = None,
        mol_js_path: Path | str | None = None,
    ) -> None:
        self.template_dir = Path(template_dir) if template_dir else Path(__file__).parent / "templates"
        self.mol_js_path = Path(mol_js_path) if mol_js_path else Path(__file__).parent / "assets" / "3Dmol-min.js"
        self.env = Environment(
            loader=FileSystemLoader(str(self.template_dir)),
            autoescape=select_autoescape(["html", "xml", "j2"]),
            trim_blocks=True,
            lstrip_blocks=True,
        )

    @staticmethod
    def _safe_inline_text(text: str) -> str:
        return re.sub(r"</script", r"<\\/script", text, flags=re.IGNORECASE)

    @staticmethod
    def _find_overlapping_sites(metadata: VariantMetadata) -> list[dict[str, Any]]:
        pos = metadata.query.pos
        return [
            site.model_dump()
            for site in metadata.functional_sites
            if site.start <= pos <= site.end
        ]

    def _structure_text_for_viewer(
        self, mapped: MappedStructure, features: StaticFeatureReport
    ) -> tuple[str, str]:
        """Prefer the mutant coordinates and carry pLDDT B-factors from the WT model.

        PDBFixer/OpenMM write PDB files with zeroed B-factors.  Without copying
        the AF pLDDT back, the cartoon would misleadingly look "very low
        confidence".  We copy only display B-factors; coordinates remain the
        mutant/relaxed model's.
        """
        display_path = features.mutant_structure_path or mapped.structure_path
        display_path = Path(display_path)
        if not display_path.is_file():
            raise VusAnalyzerError(f"报告要展示的结构文件不存在：{display_path}")
        fmt = "cif" if display_path.suffix.lower() == ".cif" else "pdb"
        if mapped.plddt_available and display_path.resolve() != Path(mapped.structure_path).resolve():
            raw = StructureMapper.load_structure(mapped.structure_path)
            raw_chain = next(raw.get_models())[mapped.chain_id]
            plddt_by_key: dict[tuple[int, str], float] = {}
            for residue in raw_chain:
                if residue.id[0] != " " or "CA" not in residue:
                    continue
                plddt_by_key[(int(residue.id[1]), str(residue.id[2]).strip())] = float(
                    residue["CA"].get_bfactor()
                )
            display = StructureMapper.load_structure(display_path)
            display_chain = next(display.get_models())[mapped.chain_id]
            for residue in display_chain:
                if residue.id[0] != " ":
                    continue
                key = (int(residue.id[1]), str(residue.id[2]).strip())
                if key not in plddt_by_key:
                    continue
                for atom in residue.get_atoms():
                    atom.set_bfactor(plddt_by_key[key])
            try:
                if fmt == "pdb":
                    buffer = io.StringIO()
                    pio = PDBIO()
                    pio.set_structure(display)
                    pio.save(buffer)
                    return buffer.getvalue(), fmt
                # No mutated mmCIF is produced by the current builder; raw WT falls through.
                return display_path.read_text(encoding="utf-8"), fmt
            except Exception as exc:
                raise VusAnalyzerError(f"为三维视图准备结构显示 B-factor 失败：{exc}") from exc
        return display_path.read_text(encoding="utf-8"), fmt

    def generate(
        self,
        metadata: VariantMetadata,
        mapped: MappedStructure,
        features: StaticFeatureReport,
        output_path: Path | str,
        *,
        score_result: ScoreResult | None = None,
        dynamic_features: DynamicFeatureReport | None = None,
        pdb_crosscheck: PdbCrossCheck | None = None,
        provenance: dict[str, Any] | None = None,
        tool_version: str = __version__,
    ) -> Path:
        if not self.mol_js_path.is_file():
            raise VusAnalyzerError(
                f"缺少离线 3Dmol.js 资源：{self.mol_js_path}。请恢复 reporting/assets/3Dmol-min.js。"
            )
        output_path = Path(output_path)
        structure_text, struct_format = self._structure_text_for_viewer(mapped, features)
        query = metadata.query
        variant_label = f"{query.gene} {query.protein_hgvs}"
        clashing_res_ids = sorted({detail.neighbor_res_seq for detail in features.clash_details})
        viewer_config = {
            "chain": mapped.chain_id,
            "resi": mapped.mapped_res_seq,
            "icode": mapped.mapped_insertion_code or "",
            "format": struct_format,
            "variantLabel": variant_label,
            "mutLabel": f"{variant_label} · Chain {mapped.chain_id}:{mapped.mapped_res_seq}",
            "clashingResIds": clashing_res_ids,
            "clashDetails": [d.model_dump() for d in features.clash_details],
            "lowConfidence": features.low_confidence_flag,
            "plddtAvailable": features.confidence_available and mapped.plddt_available,
            "geometryRelaxed": features.geometry_relaxed,
            "structureSource": mapped.source,
        }
        score_items: list[dict[str, Any]] = []
        if score_result and score_result.gate_passed and score_result.feature_contributions_log_odds:
            max_abs = max(abs(v) for v in score_result.feature_contributions_log_odds.values()) or 1.0
            for name, value in sorted(
                score_result.feature_contributions_log_odds.items(), key=lambda kv: abs(kv[1]), reverse=True
            ):
                score_items.append(
                    {
                        "name": FEATURE_LABELS.get(name, name),
                        "value": value,
                        "bar_pct": round(min(100.0, abs(value) / max_abs * 100.0), 1),
                        "positive": value >= 0,
                    }
                )
        template = self.env.get_template("report.html.j2")
        html_content = template.render(
            variant_label=variant_label,
            metadata=metadata,
            mapped=mapped,
            features=features,
            score_result=score_result,
            score_items=score_items,
            dynamic_features=dynamic_features,
            pdb_crosscheck=pdb_crosscheck,
            overlapping_sites=self._find_overlapping_sites(metadata),
            structure_text=self._safe_inline_text(structure_text),
            viewer_config_json=json.dumps(viewer_config, ensure_ascii=False).replace("<", "\\u003c"),
            mol_js=self._safe_inline_text(self.mol_js_path.read_text(encoding="utf-8")),
            generated_at=datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC"),
            tool_version=tool_version,
            provenance=provenance or {},
        )
        output_path.parent.mkdir(parents=True, exist_ok=True)
        temp_path = output_path.with_suffix(output_path.suffix + ".part")
        temp_path.write_text(html_content, encoding="utf-8")
        temp_path.replace(output_path)
        return output_path
