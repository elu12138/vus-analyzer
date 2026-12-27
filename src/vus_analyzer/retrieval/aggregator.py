"""Normalize variant input and aggregate UniProt, ClinVar and MyVariant annotations."""

from __future__ import annotations

import logging
import re
from datetime import datetime, timezone
from typing import Any
from urllib.parse import quote

from vus_analyzer.errors import (
    AmbiguousVariantError,
    RetrievalError,
    VariantInputError,
    VariantResolutionError,
)
from vus_analyzer.parsing import parse_protein_hgvs, parse_variant_spec
from vus_analyzer.retrieval.client import CachedAPIClient
from vus_analyzer.schemas import (
    AA1_TO_3,
    AA3_TO_1,
    FunctionalSite,
    MutationQuery,
    VariantMetadata,
)

logger = logging.getLogger(__name__)

UNIPROT_SEARCH_URL = "https://rest.uniprot.org/uniprotkb/search"
UNIPROT_ENTRY_URL = "https://rest.uniprot.org/uniprotkb/{accession}.json"
MYVARIANT_VARIANT_URL = "https://myvariant.info/v1/variant/{identifier}"
MYVARIANT_QUERY_URL = "https://myvariant.info/v1/query"
VEP_HGVS_URL = "https://rest.ensembl.org/vep/human/hgvs/{hgvs}"
CLINVAR_ESUMMARY_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
CLINVAR_ELINK_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/elink.fcgi"
CLINVAR_RECORD_URL = "https://www.ncbi.nlm.nih.gov/clinvar/variation/{vid}/"
UNIPROT_RECORD_URL = "https://www.uniprot.org/uniprotkb/{accession}/entry"
MYVARIANT_FIELDS = (
    "clinvar,gnomad_exome,gnomad_genome,dbnsfp.alphamissense,dbnsfp.revel,dbnsfp.genename"
)

SITE_TYPES = {
    "Active site", "Binding site", "Disulfide bond", "Domain", "Region", "Motif",
    "Site", "Modified residue",
}
REVIEW_TO_STARS = {
    "practice guideline": 4,
    "reviewed by expert panel": 3,
    "criteria provided, multiple submitters, no conflicts": 2,
    "criteria provided, single submitter": 1,
    "no assertion criteria provided": 0,
    "no classification provided": 0,
    "no classification for the individual variant": 0,
    "flagged submission": 0,
}
_P_HGVS = re.compile(r"^(?:([A-Za-z0-9]+):)?p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})$")


def review_stars(review_status: str | None) -> int | None:
    if not review_status:
        return None
    return REVIEW_TO_STARS.get(review_status.strip().lower(), 0)


def _as_list(value: Any) -> list[Any]:
    if value is None:
        return []
    return value if isinstance(value, list) else [value]


def _first_number(value: Any) -> float | None:
    if isinstance(value, bool) or value is None:
        return None
    if isinstance(value, (int, float)):
        return float(value)
    if isinstance(value, str):
        try:
            return float(value)
        except ValueError:
            return None
    if isinstance(value, list):
        for item in value:
            number = _first_number(item)
            if number is not None:
                return number
    if isinstance(value, dict):
        for item in value.values():
            number = _first_number(item)
            if number is not None:
                return number
    return None


def _max_score_pair(block: Any, score_key: str = "score", pred_key: str = "pred") -> tuple[float | None, str | None]:
    """Take the maximum across transcript-indexed dbNSFP arrays with provenance caveat."""
    if not isinstance(block, dict):
        return None, None
    raw_scores, raw_preds = block.get(score_key), block.get(pred_key)
    if isinstance(raw_scores, list) and raw_scores:
        numeric = [(i, float(v)) for i, v in enumerate(raw_scores) if isinstance(v, (int, float))]
        if not numeric:
            return None, None
        idx, best = max(numeric, key=lambda pair: pair[1])
        pred = None
        if isinstance(raw_preds, list) and idx < len(raw_preds):
            pred = raw_preds[idx]
        return best, pred
    number = _first_number(raw_scores)
    pred = raw_preds if isinstance(raw_preds, str) else None
    return number, pred


def _parse_three_letter_hgvs(p_hgvs: str) -> tuple[str, int, str] | None:
    match = _P_HGVS.match(p_hgvs.strip())
    if not match:
        return None
    _, wt3, pos_raw, mut3 = match.groups()
    wt, mut = AA3_TO_1.get(wt3.upper()), AA3_TO_1.get(mut3.upper())
    if not wt or not mut or wt == mut:
        return None
    return wt, int(pos_raw), mut


class VariantResolver:
    """Resolve free-text identifiers to one canonical protein missense variant."""

    def __init__(self, client: CachedAPIClient) -> None:
        self.client = client
        self._uniprot_cache: dict[str, dict[str, Any]] = {}

    # ---------------- UniProt ----------------
    def fetch_uniprot_entry(self, gene: str) -> dict[str, Any]:
        gene = gene.strip().upper()
        if gene in self._uniprot_cache:
            return self._uniprot_cache[gene]
        params = {
            "query": f"gene_exact:{gene} AND organism_id:9606 AND reviewed:true",
            "format": "json",
            "size": 1,
        }
        data = self.client.get_json(UNIPROT_SEARCH_URL, params=params, timeout=50)
        results = data.get("results", []) if isinstance(data, dict) else []
        if not results:
            raise VariantResolutionError(
                f"未在 UniProt 人类 Swiss-Prot 审查条目中找到基因 {gene}"
            )
        entry = results[0]
        self._uniprot_cache[gene] = entry
        return entry

    @staticmethod
    def _sequence(entry: dict[str, Any]) -> str:
        try:
            return str(entry["sequence"]["value"])
        except (KeyError, TypeError) as exc:
            raise RetrievalError("UniProt 响应缺少 canonical 序列") from exc

    # ---------------- identifier resolution ----------------
    def resolve_input(self, spec: str) -> MutationQuery:
        parsed = parse_variant_spec(spec)
        if isinstance(parsed, MutationQuery):
            # Validate canonical sequence early, before spending time on structures.
            entry = self.fetch_uniprot_entry(parsed.gene)
            self._validate_against_canonical(parsed, self._sequence(entry))
            return parsed
        if parsed.lower().startswith("rs"):
            return self.resolve_rsid(parsed)
        return self.resolve_transcript_hgvs(parsed)

    def _validate_against_canonical(self, query: MutationQuery, sequence: str) -> None:
        if query.pos > len(sequence):
            raise VariantResolutionError(
                f"{query.gene} 第 {query.pos} 位超出 UniProt canonical 长度 {len(sequence)}"
            )
        canonical_wt = sequence[query.pos - 1]
        if canonical_wt != query.wt_aa:
            raise VariantResolutionError(
                f"野生型不一致：输入为 {query.wt_aa}{query.pos}，"
                f"而 UniProt canonical 序列第 {query.pos} 位是 {canonical_wt}。"
                "请核对转录本/isoform 编号，或改用 UniProt canonical 的蛋白编号。"
            )

    def resolve_rsid(self, rsid: str) -> MutationQuery:
        data = self.client.get_json(
            MYVARIANT_VARIANT_URL.format(identifier=quote(rsid, safe="")),
            params={"assembly": "hg38", "fields": MYVARIANT_FIELDS},
            timeout=45,
        )
        records = _as_list(data)
        candidates: dict[tuple[str, str, int, str], dict[str, Any]] = {}
        annotated_records = 0
        for record in records:
            if not isinstance(record, dict):
                continue
            clinvar = record.get("clinvar")
            if not isinstance(clinvar, dict):
                continue
            annotated_records += 1
            gene_obj = clinvar.get("gene")
            gene = gene_obj.get("symbol") if isinstance(gene_obj, dict) else None
            if not gene:
                continue
            entry = self.fetch_uniprot_entry(gene)
            uniprot_id, sequence = entry["primaryAccession"], self._sequence(entry)
            proteins = _as_list(clinvar.get("hgvs", {}).get("protein"))
            for protein_hgvs in proteins:
                if not isinstance(protein_hgvs, str):
                    continue
                parsed = _parse_three_letter_hgvs(protein_hgvs)
                if parsed is None:
                    continue
                wt, pos, mut = parsed
                prefix = protein_hgvs.split(":", 1)[0] if ":" in protein_hgvs else None
                # If a UniProt accession is present it must be the canonical accession.
                # An NP_/LRG_ entry can refer to another isoform and is not accepted as proof.
                if prefix:
                    if prefix != uniprot_id:
                        continue
                elif pos > len(sequence) or sequence[pos - 1] != wt:
                    continue
                if pos > len(sequence) or sequence[pos - 1] != wt:
                    continue
                key = (gene.upper(), wt, pos, mut)
                candidates.setdefault(
                    key,
                    {
                        "record": record,
                        "gene": gene.upper(),
                        "clinvar": clinvar,
                    },
                )
        if not candidates:
            raise VariantResolutionError(
                f"{rsid} 在 MyVariant 中返回 {len(records)} 条记录，"
                f"其中 {annotated_records} 条有 ClinVar 注释，但没有一条能唯一映射到 "
                "UniProt canonical 错义蛋白变化。请改用 'GENE p.Arg175His' 或 MANE c.HGVS。"
            )
        if len(candidates) > 1:
            labels = []
            for gene, wt, pos, mut in candidates:
                labels.append(f"{gene} p.{AA1_TO_3[wt]}{pos}{AA1_TO_3[mut]}")
            raise AmbiguousVariantError(
                f"{rsid} 在 MyVariant 映射到 {len(candidates)} 个不同的 canonical 蛋白变化："
                f"{'、'.join(labels)}。rsID 在此存在多等位/多映射歧义，平台不会静默取第一条；"
                "请输入基因 + 蛋白突变或 MANE 转录本 c.HGVS。",
                labels,
            )
        (gene, wt, pos, mut), _ = next(iter(candidates.items()))
        record = candidates[(gene, wt, pos, mut)]["record"]
        clinvar = candidates[(gene, wt, pos, mut)]["clinvar"]
        coding = _as_list(clinvar.get("hgvs", {}).get("coding"))
        hgvs_c = next((c for c in coding if isinstance(c, str) and c.startswith("NM_")), None)
        return MutationQuery(
            gene=gene,
            wt_aa=wt,
            pos=pos,
            mut_aa=mut,
            rsid=rsid.lower(),
            hgvs_c=hgvs_c,
            input_spec=rsid,
        )

    def resolve_transcript_hgvs(self, hgvs: str) -> MutationQuery:
        url = VEP_HGVS_URL.format(hgvs=quote(hgvs, safe=""))
        data = self.client.get_json(
            url,
            params={"mane": 1},
            headers={"Content-Type": "application/json"},
            timeout=60,
        )
        if isinstance(data, dict) and data.get("error"):
            raise VariantResolutionError(f"Ensembl VEP 无法解析 {hgvs}: {data['error']}")
        records = _as_list(data)
        if not records or not isinstance(records[0], dict):
            raise VariantResolutionError(f"Ensembl VEP 未返回 {hgvs} 的注释结果")
        record = records[0]
        assembly = record.get("assembly_name")
        if assembly and assembly != "GRCh38":
            raise VariantResolutionError(
                f"Ensembl VEP 返回的组装版本是 {assembly}，本平台只接受 GRCh38 输入"
            )
        transcripts = record.get("transcript_consequences") or []
        mane_records = [tc for tc in transcripts if isinstance(tc, dict) and tc.get("mane_select")]
        if len(mane_records) != 1:
            raise VariantResolutionError(
                f"{hgvs} 未唯一落到 MANE Select 转录本（匹配 {len(mane_records)} 条）；"
                "请核实转录本编号/变异类型，或使用 'GENE p.Arg...' 输入。"
            )
        tc = mane_records[0]
        aa_change = tc.get("amino_acids")
        pos = tc.get("protein_start")
        terms = set(tc.get("consequence_terms") or [])
        if (
            "missense_variant" not in terms
            or not isinstance(aa_change, str)
            or "/" not in aa_change
            or not isinstance(pos, int)
        ):
            raise VariantInputError(
                f"{hgvs} 在 MANE Select 中不是可结构建模的错义变异"
                f"（consequences={sorted(terms)}, amino_acids={aa_change}）。"
            )
        wt, mut = [v.strip().upper() for v in aa_change.split("/", 1)]
        if wt not in AA1_TO_3 or mut not in AA1_TO_3 or wt == mut:
            raise VariantInputError(f"VEP 返回的氨基酸变化无法作为标准错义突变: {aa_change}")
        gene = tc.get("gene_symbol")
        if not gene:
            raise VariantResolutionError(f"VEP 未给出 {hgvs} 的基因符号")
        rsid = None
        for colocated in record.get("colocated_variants") or []:
            if isinstance(colocated, dict) and str(colocated.get("id", "")).lower().startswith("rs"):
                rsid = str(colocated["id"]).lower()
                break
        mane_refseq = str(tc.get("mane_select"))
        query = MutationQuery(
            gene=str(gene),
            wt_aa=wt,
            pos=pos,
            mut_aa=mut,
            transcript_id=mane_refseq,
            rsid=rsid,
            hgvs_c=str(record.get("input") or hgvs),
            input_spec=hgvs,
        )
        entry = self.fetch_uniprot_entry(query.gene)
        self._validate_against_canonical(query, self._sequence(entry))
        return query

    # ---------------- annotation ----------------
    @staticmethod
    def _choose_protein_record(
        hits: list[dict[str, Any]], query: MutationQuery, uniprot_id: str
    ) -> dict[str, Any] | None:
        exact_markers = {
            f"{uniprot_id}:{query.protein_hgvs}",
            f"p.{query.protein_change_3}",
            f"p.{query.protein_change_1}",
        }
        matches: list[dict[str, Any]] = []
        for hit in hits:
            clinvar = hit.get("clinvar") if isinstance(hit, dict) else None
            if not isinstance(clinvar, dict):
                continue
            proteins = set(_as_list(clinvar.get("hgvs", {}).get("protein")))
            if proteins & exact_markers:
                matches.append(hit)
        if not matches:
            return None
        # Prefer records with a variant-level ClinVar identifier and strongest review evidence.
        def rank(hit: dict[str, Any]) -> tuple[int, int, float]:
            cv = hit.get("clinvar", {})
            stars = max(
                (review_stars(str(rcv.get("review_status", ""))) or 0 for rcv in _as_list(cv.get("rcv")) if isinstance(rcv, dict)),
                default=0,
            )
            return (int(bool(cv.get("variant_id"))), stars, float(hit.get("_score") or 0))
        return sorted(matches, key=rank, reverse=True)[0]

    def _query_myvariant_by_protein(
        self, query: MutationQuery
    ) -> list[dict[str, Any]]:
        q = (
            f"clinvar.gene.symbol:{query.gene} AND "
            f"clinvar.hgvs.protein:*{query.protein_change_3}*"
        )
        data = self.client.get_json(
            MYVARIANT_QUERY_URL,
            params={"q": q, "fields": MYVARIANT_FIELDS, "size": 10},
            timeout=50,
        )
        return _as_list(data.get("hits")) if isinstance(data, dict) else []

    def fetch_clinvar_summary(self, variant_id: str | int) -> dict[str, Any] | None:
        data = self.client.get_json(
            CLINVAR_ESUMMARY_URL,
            params={"db": "clinvar", "id": str(variant_id), "retmode": "json"},
            timeout=45,
        )
        result = data.get("result", {}) if isinstance(data, dict) else {}
        record = result.get(str(variant_id))
        return record if isinstance(record, dict) and record.get("title") else None

    def fetch_related_pmids(self, variant_id: str | int, limit: int = 10) -> list[str]:
        data = self.client.get_json(
            CLINVAR_ELINK_URL,
            params={
                "dbfrom": "clinvar", "db": "pubmed", "id": str(variant_id), "retmode": "json"
            },
            timeout=45,
        )
        found: list[str] = []
        for linkset in data.get("linksets", []) if isinstance(data, dict) else []:
            for linkdb in linkset.get("linksetdbs", []):
                if linkdb.get("linkname") == "clinvar_pubmed":
                    for pmid in linkdb.get("links", []):
                        if str(pmid) not in found:
                            found.append(str(pmid))
        return found[:limit]

    def retrieve(self, query: MutationQuery) -> VariantMetadata:
        entry = self.fetch_uniprot_entry(query.gene)
        sequence = self._sequence(entry)
        self._validate_against_canonical(query, sequence)
        uniprot_id = str(entry["primaryAccession"])
        warnings: list[str] = []

        sites: list[FunctionalSite] = []
        for feature in entry.get("features", []) or []:
            if not isinstance(feature, dict) or feature.get("type") not in SITE_TYPES:
                continue
            start_obj = feature.get("location", {}).get("start", {})
            end_obj = feature.get("location", {}).get("end", {})
            start, end = start_obj.get("value"), end_obj.get("value")
            if not isinstance(start, int) or not isinstance(end, int):
                continue
            ligand = feature.get("ligand", {})
            sites.append(
                FunctionalSite(
                    type=str(feature["type"]),
                    start=start,
                    end=end,
                    description=str(feature.get("description") or ""),
                    ligand=str(ligand.get("name")) if isinstance(ligand, dict) and ligand.get("name") else None,
                )
            )

        source_urls = {
            "uniprot": UNIPROT_RECORD_URL.format(accession=uniprot_id),
            "myvariant": f"https://myvariant.info/v1/variant/{query.rsid}" if query.rsid else "https://myvariant.info/",
            "alphafold": f"https://alphafold.ebi.ac.uk/entry/{uniprot_id}",
            "clinvar": "https://www.ncbi.nlm.nih.gov/clinvar/",
        }
        annotation: dict[str, Any] = {}
        clinvar_conflicts: bool | None = None
        clinvar_conditions: list[str] = []
        clinvar_stars: int | None = None
        clinvar_significance: str | None = None
        clinvar_review_status: str | None = None
        clinvar_last_evaluated: str | None = None
        clinvar_variation_id: str | None = None
        clinvar_accession: str | None = None
        clinvar_rcv_accessions: list[str] = []
        related_pmids: list[str] = []
        gnomad_af: float | None = None
        gnomad_popmax: float | None = None
        gnomad_source: str | None = None
        alphamissense_score: float | None = None
        alphamissense_class: str | None = None
        revel_score: float | None = None
        selected_record: dict[str, Any] | None = None
        variant_id: str | None = None

        try:
            hits = self._query_myvariant_by_protein(query)
            selected_record = self._choose_protein_record(hits, query, uniprot_id)
            if selected_record is None:
                warnings.append(
                    "MyVariant/ClinVar 中没有与 UniProt canonical 精确匹配的错义记录；"
                    "该变异可能是未收录 VUS。临床注释缺失不等于良性。"
                )
            else:
                cv = selected_record.get("clinvar", {})
                variant_id = str(cv.get("variant_id")) if cv.get("variant_id") is not None else None
                rcv = [r for r in _as_list(cv.get("rcv")) if isinstance(r, dict)]
                clinvar_rcv_accessions = [str(r.get("accession")) for r in rcv if r.get("accession")]
                # RCV fallback if the variant-level esummary is unavailable.
                scored_rcv: list[tuple[int, int, dict[str, Any]]] = []
                for r in rcv:
                    stars = review_stars(str(r.get("review_status", ""))) or 0
                    origin_score = 1 if str(r.get("origin", "")).lower() == "germline" else 0
                    scored_rcv.append((stars, origin_score, r))
                if scored_rcv:
                    _, _, best_rcv = max(scored_rcv, key=lambda t: (t[0], t[1]))
                    clinvar_significance = best_rcv.get("clinical_significance")
                    clinvar_review_status = best_rcv.get("review_status")
                    clinvar_last_evaluated = best_rcv.get("last_evaluated")
                    clinvar_stars = review_stars(clinvar_review_status)
                    all_sig = {str(r.get("clinical_significance", "")).lower() for r in rcv}
                    path = any(any(term in s for term in ("pathogenic", "likely pathogenic")) and "conflict" not in s for s in all_sig)
                    benign = any(any(term in s for term in ("benign", "likely benign")) and "conflict" not in s for s in all_sig)
                    clinvar_conflicts = "conflict" in str(clinvar_significance).lower() or (path and benign)

                # Authoritative variant-level germline classification via NCBI E-utilities.
                if variant_id:
                    summary = None
                    try:
                        summary = self.fetch_clinvar_summary(variant_id)
                    except RetrievalError as exc:
                        warnings.append(f"ClinVar esummary 暂时不可用，已回退到 MyVariant 的 RCV 字段：{exc}")
                    if summary:
                        clinvar_accession = summary.get("accession_version") or summary.get("accession")
                        germline = summary.get("germline_classification") or {}
                        if germline.get("description"):
                            clinvar_significance = germline.get("description")
                            clinvar_review_status = germline.get("review_status") or clinvar_review_status
                            clinvar_last_evaluated = germline.get("last_evaluated") or clinvar_last_evaluated
                            clinvar_stars = review_stars(clinvar_review_status)
                            clinvar_conditions = [
                                str(t.get("trait_name"))
                                for t in germline.get("trait_set", [])
                                if isinstance(t, dict) and t.get("trait_name")
                            ]
                            sig_lower = str(clinvar_significance).lower()
                            clinvar_conflicts = "conflict" in sig_lower or bool(clinvar_conflicts)
                        source_urls["clinvar"] = CLINVAR_RECORD_URL.format(vid=variant_id)
                    try:
                        related_pmids = self.fetch_related_pmids(variant_id)
                    except RetrievalError as exc:
                        warnings.append(f"ClinVar 关联文献（PubMed）获取失败：{exc}")

                exome = selected_record.get("gnomad_exome") if isinstance(selected_record.get("gnomad_exome"), dict) else {}
                genome = selected_record.get("gnomad_genome") if isinstance(selected_record.get("gnomad_genome"), dict) else {}
                exome_af = _first_number(exome.get("af")) if exome else None
                genome_af = _first_number(genome.get("af")) if genome else None
                if exome_af is not None:
                    gnomad_af, gnomad_source = exome_af, "MyVariant gnomAD exomes"
                if genome_af is not None and (gnomad_af is None or genome_af > gnomad_af):
                    gnomad_af, gnomad_source = genome_af, "MyVariant gnomAD genomes"
                joint = _first_number(exome.get("popmax", {}).get("af")) if exome else None
                if joint is None and genome:
                    joint = _first_number(genome.get("popmax", {}).get("af"))
                gnomad_popmax = joint

                dbnsfp = selected_record.get("dbnsfp") if isinstance(selected_record.get("dbnsfp"), dict) else {}
                alphamissense_score, alphamissense_class = _max_score_pair(dbnsfp.get("alphamissense"))
                revel_score = _max_score_pair(dbnsfp.get("revel"))[0]
                if alphamissense_score is not None or revel_score is not None:
                    warnings.append(
                        "AlphaMissense/REVEL 字段若为多转录本数组，平台取最大值作外部参考；"
                        "它不参与 pLDDT 门控、结构评分或 ACMG 自动判定。"
                    )
        except RetrievalError as exc:
            warnings.append(f"MyVariant/ClinVar 注释暂时不可用，已保留 UniProt 序列并继续结构分析：{exc}")

        hgvs_c = query.hgvs_c
        if not hgvs_c and selected_record:
            coding = _as_list(selected_record.get("clinvar", {}).get("hgvs", {}).get("coding"))
            hgvs_c = next((c for c in coding if isinstance(c, str) and c.startswith("NM_")), None)
        genomic_hg38 = None
        if selected_record:
            cv = selected_record.get("clinvar", {})
            coords, ref, alt = cv.get("hg38"), cv.get("ref"), cv.get("alt")
            if isinstance(coords, dict) and coords.get("start") and ref and alt:
                chrom = str(cv.get("chrom") or "").removeprefix("chr")
                genomic_hg38 = f"chr{chrom}:g.{coords['start']}{ref}>{alt}"
        audit = entry.get("entryAudit", {})
        return VariantMetadata(
            query=query,
            uniprot_id=uniprot_id,
            entry_name=entry.get("uniProtkbId"),
            protein_name=(
                entry.get("proteinDescription", {})
                .get("recommendedName", {})
                .get("fullName", {})
                .get("value")
            ),
            canonical_seq=sequence,
            functional_sites=sites,
            clinvar_significance=clinvar_significance,
            clinvar_review_status=clinvar_review_status,
            clinvar_review_stars=clinvar_stars,
            clinvar_last_evaluated=clinvar_last_evaluated,
            clinvar_variation_id=clinvar_variation_id or variant_id,
            clinvar_accession=clinvar_accession,
            clinvar_conflicts=clinvar_conflicts,
            clinvar_conditions=clinvar_conditions,
            clinvar_rcv_accessions=clinvar_rcv_accessions,
            clinvar_related_pmids=related_pmids,
            clinvar_record_url=source_urls.get("clinvar"),
            gnomad_af=gnomad_af,
            gnomad_popmax_af=gnomad_popmax,
            gnomad_source=gnomad_source,
            alphamissense_score=alphamissense_score,
            alphamissense_class=alphamissense_class,
            revel_score=revel_score,
            rsid=query.rsid,
            hgvs_c=hgvs_c,
            hgvs_p=query.protein_hgvs,
            genomic_hg38=genomic_hg38,
            transcript_id=query.transcript_id,
            uniprot_entry_version=audit.get("entryVersion"),
            uniprot_annotation_date=audit.get("lastAnnotationUpdateDate"),
            source_urls=source_urls,
            retrieval_warnings=warnings,
            retrieved_at=datetime.now(timezone.utc).isoformat(timespec="seconds"),
        )


class VariantRetriever(VariantResolver):
    """Backward-compatible name used in the original design document."""

