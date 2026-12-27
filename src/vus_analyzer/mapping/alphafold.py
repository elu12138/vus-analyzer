"""Fetch AlphaFold DB models and their PAE companion files."""

from __future__ import annotations

import json
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from vus_analyzer.errors import StructureFetchError
from vus_analyzer.retrieval.client import CachedAPIClient

AFDB_API_URL = "https://alphafold.ebi.ac.uk/api/prediction/{uniprot_id}"


@dataclass(frozen=True)
class AlphaFoldModel:
    uniprot_id: str
    entry_id: str
    version: str
    cif_path: Path
    pae_path: Path | None
    source_url: str
    model_range: tuple[int, int]
    tool_used: str | None
    retrieved_at: str

    def to_dict(self) -> dict[str, Any]:
        return {
            "uniprot_id": self.uniprot_id,
            "entry_id": self.entry_id,
            "version": self.version,
            "cif_path": str(self.cif_path),
            "pae_path": str(self.pae_path) if self.pae_path else None,
            "source_url": self.source_url,
            "model_range": list(self.model_range),
            "tool_used": self.tool_used,
            "retrieved_at": self.retrieved_at,
        }


class AlphaFoldFetcher:
    def __init__(
        self,
        client: CachedAPIClient,
        struct_dir: Path | str = Path("data/structures"),
    ) -> None:
        self.client = client
        self.struct_dir = Path(struct_dir)
        self.struct_dir.mkdir(parents=True, exist_ok=True)

    @staticmethod
    def _select_entry(
        entries: list[dict[str, Any]], target_pos: int | None, expected_length: int | None
    ) -> dict[str, Any] | None:
        candidates: list[dict[str, Any]] = []
        for entry in entries:
            if not isinstance(entry, dict) or not entry.get("cifUrl"):
                continue
            start, end = entry.get("uniprotStart"), entry.get("uniprotEnd")
            start = int(start) if isinstance(start, (int, float)) else 1
            end = int(end) if isinstance(end, (int, float)) else 0
            if target_pos is not None and start <= target_pos <= end:
                candidates.append(entry)
            elif target_pos is None and expected_length and start == 1 and end == expected_length:
                candidates.append(entry)
        if not candidates and target_pos is None:
            candidates = [e for e in entries if isinstance(e, dict) and e.get("cifUrl")]
        if not candidates:
            return None
        # Prefer an entry covering the target with the longest available span.
        return max(
            candidates,
            key=lambda e: (
                (int(e.get("uniprotEnd") or 0) - int(e.get("uniprotStart") or 1)),
                -int(e.get("uniprotStart") or 1),
            ),
        )

    def fetch(
        self,
        uniprot_id: str,
        *,
        target_pos: int | None = None,
        expected_length: int | None = None,
    ) -> AlphaFoldModel:
        data = self.client.get_json(
            AFDB_API_URL.format(uniprot_id=uniprot_id), timeout=50
        )
        entries = data if isinstance(data, list) else []
        if not entries:
            raise StructureFetchError(f"AlphaFold DB 未收录 UniProt 条目 {uniprot_id}")
        entry = self._select_entry(entries, target_pos, expected_length)
        if entry is None:
            raise StructureFetchError(
                f"AlphaFold DB 的 {uniprot_id} 没有覆盖残基 {target_pos} 的模型条目"
                if target_pos is not None
                else f"AlphaFold DB 的 {uniprot_id} 没有可用单体模型"
            )
        entry_id = str(entry.get("entryId") or f"AF-{uniprot_id}-F1")
        version = str(entry.get("latestVersion") or entry.get("version") or "unknown")
        cif_url = str(entry["cifUrl"])
        pae_url = entry.get("paeDocUrl")
        cif_path = self.struct_dir / f"{entry_id}-model_v{version}.cif"
        pae_path = self.struct_dir / f"{entry_id}-pae_v{version}.json" if pae_url else None

        self.client.download_file(cif_url, cif_path, min_bytes=100)
        try:
            prefix = cif_path.read_text(encoding="utf-8", errors="ignore")[:64].lstrip()
        except OSError as exc:
            raise StructureFetchError(f"无法读取刚下载的结构文件 {cif_path}: {exc}") from exc
        if not prefix.startswith("data_"):
            raise StructureFetchError(
                f"AlphaFold 结构文件格式异常（应以 mmCIF data_ 开头）：{cif_path}"
            )
        if pae_url and pae_path:
            self.client.download_file(str(pae_url), pae_path, min_bytes=20)
            try:
                parsed = json.loads(pae_path.read_text(encoding="utf-8"))
            except (OSError, ValueError) as exc:
                raise StructureFetchError(f"AlphaFold PAE JSON 无法解析：{pae_path}") from exc
            if not isinstance(parsed, (list, dict)):
                raise StructureFetchError(f"AlphaFold PAE JSON 结构异常：{pae_path}")

        return AlphaFoldModel(
            uniprot_id=uniprot_id,
            entry_id=entry_id,
            version=version,
            cif_path=cif_path,
            pae_path=pae_path,
            source_url=cif_url,
            model_range=(
                int(entry.get("uniprotStart") or 1),
                int(entry.get("uniprotEnd") or expected_length or 0),
            ),
            tool_used=entry.get("toolUsed"),
            retrieved_at=datetime.now(timezone.utc).isoformat(timespec="seconds"),
        )

