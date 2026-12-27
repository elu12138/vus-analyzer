"""Pairwise sequence alignment and structure-residue calibration."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from Bio import Align
from Bio.PDB import MMCIFParser, PDBParser
from Bio.PDB.Structure import Structure

from vus_analyzer.errors import MappingError, WildTypeMismatchError
from vus_analyzer.schemas import AA3_TO_1, MutationQuery, MappedStructure, VariantMetadata


@dataclass
class _AlignedChain:
    chain: object
    residues: list[object]
    sequence: str
    residue_numbers: list[int]


class StructureMapper:
    """Map canonical UniProt positions through an explicit pairwise alignment.

    Never index a structure by the clinical residue number directly.  The
    aligned column for the requested canonical residue is found first; the
    structural residue name is then checked against the requested wild-type AA.
    """

    def __init__(self) -> None:
        self.aligner = Align.PairwiseAligner()
        self.aligner.mode = "global"
        self.aligner.match_score = 2.0
        self.aligner.mismatch_score = -1.0
        self.aligner.open_gap_score = -8.0
        self.aligner.extend_gap_score = -0.5
        # Terminal gaps are free for a fragment/domain structure; internal gaps use
        # the affine open/extend penalties above.  These are the Biopython 1.89
        # attribute names (target_end_gap_score no longer exists).
        self.aligner.end_gap_score = 0.0

    @staticmethod
    def load_structure(path: Path | str) -> Structure:
        structure_path = Path(path)
        if not structure_path.is_file():
            raise MappingError(f"结构文件不存在：{structure_path}")
        suffix = structure_path.suffix.lower()
        try:
            if suffix == ".cif":
                return MMCIFParser(QUIET=True, auth_chains=True).get_structure(
                    "protein", str(structure_path)
                )
            if suffix in {".pdb", ".ent"}:
                return PDBParser(QUIET=True).get_structure("protein", str(structure_path))
        except Exception as exc:
            raise MappingError(f"无法解析结构文件 {structure_path.name}: {exc}") from exc
        raise MappingError(f"不支持的结构文件后缀 {structure_path.suffix!r}，需要 .cif/.pdb")

    @staticmethod
    def _extract_chain(structure: Structure, chain_id: str) -> _AlignedChain:
        try:
            model = next(structure.get_models())
            chain = model[chain_id]
        except KeyError as exc:
            available = [c.id for c in next(structure.get_models()).get_chains()]
            raise MappingError(
                f"结构中不存在链 {chain_id!r}；可用链：{', '.join(available) or '无'}"
            ) from exc
        residues, letters, numbers = [], [], []
        for residue in chain:
            hetflag = residue.id[0]
            resname = residue.get_resname().strip().upper()
            if hetflag == " " and resname in AA3_TO_1:
                residues.append(residue)
                numbers.append(int(residue.id[1]))
                letters.append(AA3_TO_1[resname])
            elif hetflag == " " and resname in {"MSE", "SEC", "PYL"}:
                # Selenomethionine is a common crystallographic surrogate for Met.
                residues.append(residue)
                numbers.append(int(residue.id[1]))
                letters.append({"MSE": "M", "SEC": "C", "PYL": "K"}[resname])
        return _AlignedChain(chain, residues, "".join(letters), numbers)

    @staticmethod
    def list_chains(path: Path | str) -> list[str]:
        structure = StructureMapper.load_structure(path)
        return [chain.id for chain in next(structure.get_models()).get_chains()]

    def map_residue(
        self,
        metadata: VariantMetadata,
        structure_path: Path | str,
        pae_path: Path | str | None = None,
        chain_id: str = "A",
        *,
        source: str = "AlphaFoldDB",
        structure_version: str | None = None,
        source_url: str | None = None,
    ) -> MappedStructure:
        query: MutationQuery = metadata.query
        canonical = metadata.canonical_seq
        if query.pos > len(canonical):
            raise MappingError(
                f"查询位点 {query.pos} 超出 canonical 序列长度 {len(canonical)}"
            )
        canonical_wt = canonical[query.pos - 1]
        if canonical_wt != query.wt_aa:
            raise WildTypeMismatchError(
                f"metadata 内部不一致：输入 WT {query.wt_aa}{query.pos}，"
                f"但 canonical 第 {query.pos} 位是 {canonical_wt}"
            )
        structure = self.load_structure(structure_path)
        aligned = self._extract_chain(structure, chain_id)
        if not aligned.sequence:
            raise MappingError(f"链 {chain_id} 没有可用的标准氨基酸残基")

        try:
            alignment = self.aligner.align(aligned.sequence, canonical)[0]
        except Exception as exc:  # alignment can fail on pathological input lengths
            raise MappingError(f"序列比对失败：{exc}") from exc

        target_idx = query.pos - 1
        mapped_idx: int | None = None
        matches = 0
        columns_with_both = 0
        query_covered = 0
        # .aligned describes ungapped aligned blocks as half-open intervals.
        aligned_blocks = alignment.aligned
        for (t_start, t_end), (q_start, q_end) in zip(aligned_blocks[0], aligned_blocks[1]):
            if (t_end - t_start) != (q_end - q_start):
                # Defensive: should hold for PairwiseAligner.aligned.
                continue
            columns_with_both += int(q_end - q_start)
            query_covered += int(q_end - q_start)
            for t_pos, q_pos in zip(range(t_start, t_end), range(q_start, q_end)):
                if aligned.sequence[t_pos] == canonical[q_pos]:
                    matches += 1
            if q_start <= target_idx < q_end:
                mapped_idx = int(t_start + (target_idx - q_start))
        if mapped_idx is None:
            raise MappingError(
                f"UniProt 第 {query.pos} 位落在结构链 {chain_id} 的比对缺口（缺失区）中，"
                "无法在不臆造坐标的情况下映射；请改用覆盖该环区的实验结构或等待更新模型。"
            )
        struct_wt = aligned.sequence[mapped_idx]
        struct_res = aligned.residues[mapped_idx]
        struct_number = aligned.residue_numbers[mapped_idx]
        if struct_wt != query.wt_aa:
            raise WildTypeMismatchError(
                f"野生型残基熔断：输入 {query.wt_aa}{query.pos}，"
                f"但结构链 {chain_id}:{struct_number} 实际为 {struct_wt}（{struct_res.get_resname()}）。"
                "这可能是 isoform/编号偏移或比对不可靠，已停止下游计算。"
            )
        identity = matches / columns_with_both if columns_with_both else 0.0
        coverage = query_covered / max(len(canonical), 1)
        notes = []
        if identity < 0.95:
            notes.append(
                f"序列一致度 {identity:.1%} 低于 95%，结构建模可信度需谨慎评估。"
            )
        if source == "PDB":
            notes.append("实验结构：pLDDT 在 PDB 中不存在，B-factor 不会被当作 pLDDT。")
        return MappedStructure(
            source="PDB" if source == "PDB" else "AlphaFoldDB",
            structure_path=Path(structure_path),
            pae_path=Path(pae_path) if pae_path else None,
            chain_id=chain_id,
            mapped_res_seq=struct_number,
            mapped_insertion_code=str(struct_res.id[2]).strip(),
            source_uniprot_pos=query.pos,
            wt_aa_in_canonical=canonical_wt,
            wt_aa_in_structure=struct_wt,
            alignment_identity=round(identity, 4),
            alignment_coverage=round(coverage, 4),
            mapping_method="global_pairwise_alignment_to_structure_coordinates",
            structure_version=structure_version,
            source_url=source_url,
            plddt_available=(source != "PDB"),
            mapping_notes=notes,
        )
