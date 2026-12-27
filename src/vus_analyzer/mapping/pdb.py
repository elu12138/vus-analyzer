"""Optional RCSB PDB / PDBe SIFTS experimental-structure cross-check.

The primary structural model remains AlphaFold DB (it carries pLDDT/PAE for
the confidence gate).  This module independently calls RCSB PDB and PDBe
SIFTS to map the same UniProt residue in an experimental structure and let the
common pairwise aligner verify the actual wild-type residue.
"""

from __future__ import annotations

import json
import re
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from vus_analyzer.errors import StructureFetchError
from vus_analyzer.retrieval.client import CachedAPIClient

PDB_ID_RE = re.compile(r"^[0-9A-Za-z]{4}$")
RCSB_ENTRY_URL = "https://data.rcsb.org/rest/v1/core/entry/{pdb_id}"
PDB_FILE_URL = "https://files.rcsb.org/download/{pdb_id}.cif"
SIFTS_UNIPROT_URL = "https://www.ebi.ac.uk/pdbe/api/mappings/uniprot/{pdb_id}"


@dataclass(frozen=True)
class PDBModel:
    pdb_id: str
    uniprot_id: str
    cif_path: Path
    sifts_path: Path
    title: str | None
    method: str | None
    resolution_angstrom: float | None
    revision_date: str | None
    source_url: str
    sifts_url: str
    mappings: list[dict[str, Any]] = field(default_factory=list)
    retrieved_at: str = ""

    def to_dict(self) -> dict[str, Any]:
        return {
            "pdb_id": self.pdb_id,
            "uniprot_id": self.uniprot_id,
            "cif_path": str(self.cif_path),
            "sifts_path": str(self.sifts_path),
            "title": self.title,
            "method": self.method,
            "resolution_angstrom": self.resolution_angstrom,
            "revision_date": self.revision_date,
            "source_url": self.source_url,
            "sifts_url": self.sifts_url,
            "mappings": self.mappings,
            "retrieved_at": self.retrieved_at,
        }


class PdbFetcher:
    """Fetch RCSB PDB coordinates and the official PDBe SIFTS UniProt mapping."""

    def __init__(self, client: CachedAPIClient, struct_dir: Path | str = Path("data/structures/pdb")) -> None:
        self.client = client
        self.struct_dir = Path(struct_dir)
        self.struct_dir.mkdir(parents=True, exist_ok=True)

    @staticmethod
    def _normalize_mappings(payload: Any, pdb_id: str, uniprot_id: str) -> list[dict[str, Any]]:
        if not isinstance(payload, dict):
            return []
        pdb_block = next(
            (value for key, value in payload.items() if str(key).lower() == pdb_id.lower()),
            None,
        )
        if not isinstance(pdb_block, dict):
            return []
        uniprot_block = next(
            (value for key, value in pdb_block.items() if str(key).lower() == "uniprot"),
            None,
        )
        if not isinstance(uniprot_block, dict):
            return []
        target = next(
            (value for key, value in uniprot_block.items() if str(key).upper() == uniprot_id.upper()),
            None,
        )
        if not isinstance(target, dict):
            return []
        mappings = target.get("mappings") or []
        return [m for m in mappings if isinstance(m, dict) and m.get("chain_id")]

    def fetch(self, pdb_id: str, uniprot_id: str) -> PDBModel:
        pdb_id = pdb_id.strip().upper()
        if not PDB_ID_RE.match(pdb_id):
            raise StructureFetchError(f"PDB ID 应为 4 位字母数字，收到 {pdb_id!r}")
        try:
            meta = self.client.get_json(RCSB_ENTRY_URL.format(pdb_id=pdb_id), timeout=45)
        except Exception as exc:
            raise StructureFetchError(f"RCSB PDB 元数据接口失败（{pdb_id}）：{exc}") from exc
        if not isinstance(meta, dict):
            raise StructureFetchError(f"RCSB PDB 返回了非对象元数据：{pdb_id}")

        try:
            sifts_payload = self.client.get_json(
                SIFTS_UNIPROT_URL.format(pdb_id=pdb_id.lower()), timeout=45
            )
        except Exception as exc:
            raise StructureFetchError(f"PDBe SIFTS 映射接口失败（{pdb_id}）：{exc}") from exc
        mappings = self._normalize_mappings(sifts_payload, pdb_id, uniprot_id)
        if not mappings:
            raise StructureFetchError(
                f"PDB {pdb_id} 的 SIFTS 映射中没有 UniProt {uniprot_id}；该结构不能作为此蛋白的交叉核对"
            )

        entry_info = meta.get("rcsb_entry_info") or {}
        resolution = entry_info.get("resolution_combined")
        resolution_value = None
        if isinstance(resolution, list) and resolution:
            resolution = resolution[0]
        try:
            resolution_value = float(resolution) if resolution is not None else None
        except (TypeError, ValueError):
            resolution_value = None
        accession = meta.get("rcsb_accession_info") or {}
        revision = str(accession.get("revision_date") or "")[:10] or None
        major = accession.get("major_revision")
        minor = accession.get("minor_revision")
        revision_tag = f"rev{major}.{minor}" if major is not None else "rev"
        revision_tag = re.sub(r"[^A-Za-z0-9._-]", "_", revision_tag)

        cif_path = self.struct_dir / f"PDB-{pdb_id}-{revision_tag}.cif"
        sifts_path = self.struct_dir / f"PDB-{pdb_id}-{revision_tag}-sifts.json"
        self.client.download_file(
            PDB_FILE_URL.format(pdb_id=pdb_id), cif_path, timeout=120, min_bytes=100
        )
        try:
            prefix = cif_path.read_text(encoding="utf-8", errors="ignore")[:64].lstrip()
        except OSError as exc:
            raise StructureFetchError(f"无法读取 PDB 结构文件 {cif_path}: {exc}") from exc
        if not prefix.startswith("data_"):
            raise StructureFetchError(f"PDB 文件格式异常（应以 mmCIF data_ 开头）：{cif_path}")
        sifts_path.write_text(
            json.dumps(sifts_payload, ensure_ascii=False, indent=2), encoding="utf-8"
        )
        method = entry_info.get("experimental_method")
        if not method:
            exptl = meta.get("exptl")
            method = exptl[0].get("method") if isinstance(exptl, list) and exptl else None
        return PDBModel(
            pdb_id=pdb_id,
            uniprot_id=uniprot_id,
            cif_path=cif_path,
            sifts_path=sifts_path,
            title=(meta.get("struct") or {}).get("title"),
            method=str(method) if method else None,
            resolution_angstrom=resolution_value,
            revision_date=revision,
            source_url=PDB_FILE_URL.format(pdb_id=pdb_id),
            sifts_url=SIFTS_UNIPROT_URL.format(pdb_id=pdb_id.lower()),
            mappings=mappings,
            retrieved_at=datetime.now(timezone.utc).isoformat(timespec="seconds"),
        )
