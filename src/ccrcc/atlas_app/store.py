"""Read-only SQLite atlas store, multi-omic prioritized retrieval, and plot-data extraction (zero writes, zero network)."""
from __future__ import annotations

import hashlib
import json
import re
import sqlite3
from pathlib import Path
from typing import Any

from rank_bm25 import BM25Okapi

from .contracts import AtlasManifest, AtlasRef, RetrievedEvidence, SUPPORTED_SCHEMA_VERSION

_TOKEN_RE = re.compile(r"[a-z0-9][a-z0-9_.:-]*", re.I)
_EVIDENCE_ID_RE = re.compile(r"\bEV:[a-z0-9_]+:[a-f0-9]{6,}\b", re.I)
_STOPWORDS = {
    "what", "which", "where", "when", "does", "show", "about", "from", "with", "that", "this",
    "have", "there", "their", "been", "into", "over", "under", "between", "against", "among",
    "atlas", "report", "gene", "genes", "evidence",
}

# Lower value = shown first. The order follows how the atlas reads a candidate: tumour against normal (RNA, protein), replication, purity, dependency,
# mutation and copy number, cells and tissue, surface and safety, genetics and mouse, structure, outside knowledge; verbatim literature last.
EVIDENCE_TYPE_PRIORITY: dict[str, int] = {
    "omics_de": 0, "confirmatory_replication": 1, "tcga_de": 2, "tcga_survival": 3, "purity": 4, "depmap_dependency": 5,
    "somatic_recurrence": 6, "omics_cnv": 7, "cis_dosage": 8, "omics_rna_protein_correlation": 9, "phosphosite_de": 10, "kinase_activity": 11,
    "sc_tumor_vs_pt": 12, "sc_summary": 13, "sc_celltype_expression": 14, "sc_replication": 15, "spatial_summary": 16, "spatial_expresser": 17,
    "spatial_neighborhood": 18, "adc_profile": 19, "immune_profile": 20, "subtype_profile": 21, "normal_proteome": 22, "target_safety": 22,
    "germline_etiology_mr": 23, "mouse_kidney": 24, "structural_context": 25, "alphafold_model": 26, "ligand_site_validation": 26,
    "treatment_response": 27, "prism_response": 28, "open_targets_drug": 29, "open_targets_tractability": 30, "open_targets_association": 31,
    "tf_activity": 32, "pathway_activity": 33, "cell_communication": 34, "discovery_profile": 35, "analysis_ranking": 36, "convergence_v4": 37,
    "replication_cohorts": 40, "cohort_metadata": 45, "uniprot_entry": 75, "pubtator_relations": 81, "pubtator_annotation": 93, "string_interaction": 91,
    "pathway_membership": 90, "literature_relation": 84, "literature_review": 84, "pubmed_quote": 85, "provenance": 95,
}


def evidence_priority(ev_type: str) -> int:
    return EVIDENCE_TYPE_PRIORITY.get(ev_type, 50)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _tokenize(text: str) -> list[str]:
    return [t.lower() for t in _TOKEN_RE.findall(text or "") if len(t) >= 2]


def _format_excerpt(ev: dict[str, Any]) -> str:
    et = ev.get("type", "record")
    src = ev.get("source", "")
    gene = ev.get("gene")
    parts = [f"[{et}] {src}"]
    if gene:
        parts.append(f"gene={gene}")
    for key in ("cohort", "contrast", "layer", "name", "drug", "max_clinical_stage", "status", "suitability", "dominant_lineage"):
        if ev.get(key) not in (None, ""):
            parts.append(f"{key}={ev[key]}")
    for key in (
        "log2fc", "meta_log2fc", "log2_ratio", "protein_conf_log2fc", "adjusted_log2fc", "retained_fraction",
        "padj", "odds_ratio_per_sd", "beta", "hr_per_sd", "selectivity", "mean_effect_ccrcc",
        "cohorts_up", "cohorts_down", "cohorts_significant_up", "cohorts_significant_down", "rank", "score",
    ):
        val = ev.get(key)
        if isinstance(val, (int, float)) and not isinstance(val, bool):
            parts.append(f"{key}={val:.4g}" if isinstance(val, float) else f"{key}={val}")
    for key in ("summary", "sentence", "verdict", "description", "text"):
        val = ev.get(key)
        if isinstance(val, str) and val.strip():
            parts.append(val.strip()[:200])
            break
    return " · ".join(parts)


class ReadOnlyAtlasStore:
    """Strictly read-only SQLite wrapper compatible with ccrcc.verify.Verifier (the same read API as GraphStore)."""

    def __init__(self, pkg_dir: Path):
        self.pkg_dir = Path(pkg_dir).resolve()
        manifest_path = self.pkg_dir / "manifest.json"
        if not manifest_path.exists():
            raise FileNotFoundError(f"Package manifest missing: {manifest_path}")
        self.manifest = AtlasManifest.model_validate_json(manifest_path.read_text(encoding="utf-8"))
        if self.manifest.schema_version != SUPPORTED_SCHEMA_VERSION:
            raise ValueError(
                f"Incompatible schema_version {self.manifest.schema_version!r} "
                f"(expected {SUPPORTED_SCHEMA_VERSION!r})"
            )
        self.manifest_sha256 = sha256_file(manifest_path)
        self.db_path = self.pkg_dir / "kg.sqlite"
        if not self.db_path.exists():
            raise FileNotFoundError(f"Package database missing: {self.db_path}")
        uri = f"file:{self.db_path.as_posix()}?mode=ro"
        self.conn = sqlite3.connect(uri, uri=True, check_same_thread=False)
        self.conn.row_factory = sqlite3.Row
        self.conn.execute("PRAGMA query_only = ON")
        self._chunks: list[dict[str, Any]] | None = None
        self._bm25: BM25Okapi | None = None

    def close(self) -> None:
        self.conn.close()

    def __enter__(self) -> ReadOnlyAtlasStore:
        return self

    def __exit__(self, *args) -> None:
        self.close()

    @property
    def ref(self) -> AtlasRef:
        return AtlasRef(
            atlas_id=self.manifest.atlas_id,
            version=self.manifest.version,
            schema_version=self.manifest.schema_version,
            disease=self.manifest.disease,
            contrast_label=self.manifest.contrast_label,
            is_synthetic=self.manifest.is_synthetic,
            redistributable=self.manifest.redistributable,
            manifest_sha256=self.manifest_sha256,
        )

    # ------------------------------------------------------------ GraphStore-compatible read API
    @staticmethod
    def _node(row) -> dict[str, Any]:
        return {"id": row["id"], "type": row["type"], "name": row["name"], **json.loads(row["props"])}

    @staticmethod
    def _evidence(row) -> dict[str, Any]:
        return {
            "evidence_id": row["id"],
            "type": row["type"],
            "source": row["source"],
            "date": row["date"],
            **json.loads(row["props"]),
        }

    def get_node(self, node_id: str) -> dict[str, Any] | None:
        r = self.conn.execute("SELECT * FROM nodes WHERE id = ?", (node_id,)).fetchone()
        return self._node(r) if r else None

    def _alias_lookup(self, entity: str) -> str | None:
        """Resolve an unambiguous previous/alias HGNC symbol without inventing nonexistent genes."""
        key = entity.strip().upper()
        if not key:
            return None
        if not hasattr(self, "_pkg_aliases"):
            alias_path = self.pkg_dir / "aliases.json"
            if alias_path.is_file():
                try:
                    raw = json.loads(alias_path.read_text(encoding="utf-8"))
                    if isinstance(raw, dict):
                        # Only unambiguous 1-to-1 string mappings are accepted; lists/multi-target entries are skipped
                        self._pkg_aliases = {
                            str(k).strip().upper(): v.strip().upper()
                            for k, v in raw.items()
                            if isinstance(v, str) and v.strip()
                        }
                    else:
                        self._pkg_aliases = {}
                except (OSError, ValueError):
                    self._pkg_aliases = {}
            else:
                self._pkg_aliases = {}
        if key in self._pkg_aliases:
            return self._pkg_aliases[key]
        try:
            from ..literature_entities import resolve_gene
            resolved = resolve_gene(entity)
            if resolved and resolved.upper() != key:
                return resolved.upper()
        except Exception:
            pass
        _BUILTIN_HGNC_PREV = {
            "IL8": "CXCL8",
            "NDUFA4L2": "COXFA4L2",
            "PDL1": "CD274",
            "PD-L1": "CD274",
            "CAIX": "CA9",
            "HIF2A": "EPAS1",
            "VEGF": "VEGFA",
            "MASPIN": "SERPINB5",
            "P40": "IL12B",
            "TNFA": "TNF",
            "TNFALPHA": "TNF",
            "IL1R": "IL1R1",
        }
        return _BUILTIN_HGNC_PREV.get(key)

    def resolve_with_alias(self, entity: str) -> tuple[dict[str, Any] | None, bool]:
        """Resolve an entity to a graph node, returning (node, alias_resolved). Never fabricates."""
        n = self.get_node(entity)
        if n:
            return n, False
        rows = self.conn.execute(
            "SELECT * FROM nodes WHERE LOWER(name) = LOWER(?) ORDER BY CASE type WHEN 'Gene' THEN 0 ELSE 1 END LIMIT 1",
            (entity,),
        ).fetchall()
        if rows:
            return self._node(rows[0]), False
        cand = self._alias_lookup(entity)
        if cand and cand.lower() != entity.strip().lower():
            rows = self.conn.execute(
                "SELECT * FROM nodes WHERE LOWER(name) = LOWER(?) AND type = 'Gene' LIMIT 1",
                (cand,),
            ).fetchall()
            if rows:
                return self._node(rows[0]), True
        return None, False

    def resolve(self, entity: str) -> dict[str, Any] | None:
        node, _ = self.resolve_with_alias(entity)
        return node

    def check_evidence_ids(self, ids: list[str]) -> dict[str, list[str]]:
        if not ids:
            return {"valid": [], "invalid": []}
        q = ",".join("?" * len(ids))
        found = {r[0] for r in self.conn.execute(f"SELECT id FROM evidence WHERE id IN ({q})", ids)}
        return {"valid": [i for i in ids if i in found], "invalid": [i for i in ids if i not in found]}

    def get_evidence(self, ids: list[str]) -> list[dict[str, Any]]:
        if not ids:
            return []
        q = ",".join("?" * len(ids))
        rows = {
            r["id"]: self._evidence(r)
            for r in self.conn.execute(f"SELECT * FROM evidence WHERE id IN ({q})", ids)
        }
        return [rows[i] for i in ids if i in rows]

    @staticmethod
    def _rank_evidence_diverse(evs: list[dict[str, Any]], limit: int) -> list[dict[str, Any]]:
        """Sort evidence by multi-omic priority and round-robin across types so key layers appear first."""
        def _inner_key(ev: dict[str, Any]) -> tuple:
            layer_rank = {"rna": 0, "protein": 1, "phospho": 2}.get(str(ev.get("layer") or "").lower(), 3)
            sig_rank = 0 if ev.get("significant") else 1
            return (evidence_priority(ev["type"]), ev["type"], layer_rank, sig_rank, ev["evidence_id"])

        sorted_evs = sorted(evs, key=_inner_key)
        buckets: dict[str, list[dict[str, Any]]] = {}
        for ev in sorted_evs:
            buckets.setdefault(ev["type"], []).append(ev)

        ordered_types = sorted(buckets.keys(), key=lambda t: (evidence_priority(t), t))
        out: list[dict[str, Any]] = []
        idx = 0
        while len(out) < limit:
            added = False
            for et in ordered_types:
                bucket = buckets[et]
                if idx < len(bucket):
                    out.append(bucket[idx])
                    added = True
                    if len(out) >= limit:
                        break
            if not added:
                break
            idx += 1
        return out

    def evidence_for(self, node_id: str, limit: int = 50, *, raw: bool = False) -> list[dict[str, Any]]:
        """Fetch evidence records linked to node_id.

        When raw=False (default), prioritizes high-signal multi-omic summary layers using
        priority-ordered round-robin so top results span expression, proteomics, genetics/dependency,
        single-cell, safety, and drug records instead of returning arbitrary SQLite row order.
        """
        fetch_cap = limit if raw else max(limit * 10, 500)
        rows = self.conn.execute(
            """
            SELECT DISTINCT e.*
            FROM claims c
            JOIN evidence e ON e.id = c.evidence_id
            WHERE c.subject = ? OR c.object = ?
            LIMIT ?
            """,
            (node_id, node_id, fetch_cap),
        ).fetchall()
        evs = [self._evidence(r) for r in rows]
        if raw or len(evs) <= 1:
            return evs[:limit]
        return self._rank_evidence_diverse(evs, limit=limit)

    def stats(self) -> dict[str, Any]:
        nodes = self.conn.execute("SELECT COUNT(*) FROM nodes").fetchone()[0]
        ev = self.conn.execute("SELECT COUNT(*) FROM evidence").fetchone()[0]
        claims = self.conn.execute("SELECT COUNT(*) FROM claims").fetchone()[0]
        by_type = dict(self.conn.execute("SELECT type, COUNT(*) FROM evidence GROUP BY type ORDER BY COUNT(*) DESC").fetchall())
        return {"nodes": nodes, "evidence": ev, "claims": claims, "evidence_by_type": by_type}

    # ------------------------------------------------------------ Offline explorer & retrieval
    def to_retrieved(self, ev: dict[str, Any]) -> RetrievedEvidence:
        props = {k: v for k, v in ev.items() if k not in ("evidence_id", "type", "source", "date")}
        return RetrievedEvidence(
            evidence_id=ev["evidence_id"],
            atlas_id=self.manifest.atlas_id,
            atlas_version=self.manifest.version,
            type=ev["type"],
            source=ev["source"],
            gene=ev.get("gene"),
            date=ev.get("date"),
            excerpt=_format_excerpt(ev),
            props=props,
        )

    def explore_id(self, ev_id: str) -> RetrievedEvidence | None:
        recs = self.get_evidence([ev_id])
        return self.to_retrieved(recs[0]) if recs else None

    def explore_gene(self, symbol: str, limit: int = 20) -> list[RetrievedEvidence]:
        node = self.resolve(symbol)
        if not node:
            return []
        evs = self.evidence_for(node["id"], limit=limit)
        return [self.to_retrieved(e) for e in evs]

    def list_cohorts(self) -> list[RetrievedEvidence]:
        """List distinct cohort/dataset provenance records of the ccRCC and demo packages."""
        # 1. Explicit cohort_metadata records (demo & builder packages)
        meta_rows = self.conn.execute(
            "SELECT * FROM evidence WHERE type = 'cohort_metadata' ORDER BY id"
        ).fetchall()
        if meta_rows:
            return [self.to_retrieved(self._evidence(r)) for r in meta_rows]

        # 2. Representative records per cohort/dataset source across primary DE & multi-omic tables
        rows = self.conn.execute(
            """
            SELECT * FROM evidence
            WHERE type IN ('omics_de', 'tcga_de', 'proteomics_de', 'confirmatory_replication', 'depmap_dependency')
            GROUP BY type, source, json_extract(props, '$.cohort')
            ORDER BY type, source, id
            """
        ).fetchall()
        seen_keys: set[str] = set()
        out: list[RetrievedEvidence] = []
        for r in rows:
            ev = self._evidence(r)
            cohort_key = str(ev.get("cohort") or ev.get("source") or ev["evidence_id"])
            if cohort_key not in seen_keys:
                seen_keys.add(cohort_key)
                out.append(self.to_retrieved(ev))
        return out

    def plot_data_for_gene(self, symbol: str) -> dict[str, Any]:
        """Return structured, evidence-backed series for plotting a gene without fabricating numbers."""
        node = self.resolve(symbol)
        if not node:
            return {
                "found": False,
                "atlas_id": self.manifest.atlas_id,
                "atlas_version": self.manifest.version,
                "disease": self.manifest.disease,
                "gene": symbol,
                "error": f"Entity '{symbol}' not found in {self.manifest.atlas_id}@{self.manifest.version}",
            }

        evs = self.evidence_for(node["id"], limit=2000, raw=True)
        expression_series: list[dict[str, Any]] = []
        composition_or_purity: list[dict[str, Any]] = []
        genetics_and_dependency: list[dict[str, Any]] = []
        safety_and_drugs: list[dict[str, Any]] = []
        spatial_records: list[dict[str, Any]] = []
        single_cell_records: list[dict[str, Any]] = []

        def keep(ev: dict[str, Any], fields: tuple[str, ...]) -> dict[str, Any]:
            return {k: ev[k] for k in fields if k in ev}

        for ev in evs:
            et = ev["type"]
            if et in ("omics_de", "tcga_de", "sc_tumor_vs_pt"):
                lfc = ev.get("log2fc")
                if isinstance(lfc, (int, float)) and not isinstance(lfc, bool):
                    expression_series.append({
                        "evidence_id": ev["evidence_id"], "type": et, "source": ev["source"],
                        "cohort": ev.get("cohort") or ev["source"],
                        "layer": ev.get("layer") or ("single_cell" if et == "sc_tumor_vs_pt" else "rna"),
                        "contrast": ev.get("comparison") or ev.get("contrast") or self.manifest.contrast_label,
                        "log2fc": lfc, "padj": ev.get("padj"), "significant": ev.get("significant"),
                    })
            elif et == "confirmatory_replication":
                for layer, lfc_key, padj_key in (("protein_confirmatory", "protein_conf_log2fc", "protein_conf_padj"),
                                                 ("protein_discovery", "protein_discovery_log2fc", "protein_discovery_padj")):
                    if isinstance(ev.get(lfc_key), (int, float)) and not isinstance(ev.get(lfc_key), bool):
                        expression_series.append({
                            "evidence_id": ev["evidence_id"], "type": et, "source": ev["source"], "cohort": "CPTAC-confirmatory" if "conf" in layer else "CPTAC-discovery",
                            "layer": "protein", "contrast": self.manifest.contrast_label, "log2fc": ev[lfc_key], "padj": ev.get(padj_key), "metric_field": lfc_key,
                        })
            elif et == "purity":
                composition_or_purity.append({"evidence_id": ev["evidence_id"], "type": et, "source": ev["source"],
                                              "data": keep(ev, ("rna_lfc_at_purity1", "rna_lfc_at_purity1_se", "rna_purity_rho", "rna_purity_padj", "n_tumors", "purity_source"))})
            elif et in ("depmap_dependency", "somatic_recurrence", "tcga_survival", "omics_cnv", "cis_dosage", "germline_etiology_mr", "mouse_kidney"):
                genetics_and_dependency.append({"evidence_id": ev["evidence_id"], "type": et, "source": ev["source"], "data": keep(ev, (
                    "layer", "exposure", "tissue_or_cell", "outcome", "method", "beta", "se", "odds_ratio_per_sd", "q", "p", "direction", "significant",
                    "mean_effect_ccrcc", "mean_effect_other", "selectivity", "frac_ccrcc_dependent", "n_ccrcc_lines", "common_essential",
                    "freq", "mutated_patients", "patients", "obs_exp", "hr_per_sd", "log_hr_per_sd", "endpoint", "loss_freq", "gain_freq", "arm",
                    "rna_rho", "rna_padj", "kidney_genotypes", "kidney_neoplasia_genotypes", "padj"))})
            elif et in ("normal_proteome", "adc_profile", "immune_profile", "subtype_profile", "open_targets_drug", "open_targets_tractability", "structural_context", "target_safety"):
                safety_and_drugs.append({"evidence_id": ev["evidence_id"], "type": et, "source": ev["source"], "data": keep(ev, (
                    "drug", "max_clinical_stage", "suitability", "surface_call", "surface_score", "vital_organ_staining_level", "vital_organ_tissue", "kidney_staining_level",
                    "vital_protein_enriched", "vital_protein_max_tissue", "vital_protein_ts_max", "known_adc_or_radioligand_target", "immune_target_score",
                    "immune_cell_share_of_tumour_transcripts", "rho_with_cd8_t_cells", "VHL", "PBRM1", "BAP1", "SETD2", "ccA_ccB", "structural_context_score",
                    "mean_plddt", "n_accessible_lysines", "loeuf", "strongly_constrained"))})
            elif et in ("spatial_summary", "spatial_expresser", "spatial_neighborhood"):
                spatial_records.append({"evidence_id": ev["evidence_id"], "type": et, "source": ev["source"], "data": keep(ev, (
                    "n_high_spots", "n_sections", "enriched_neighbors", "in_situ_expressers", "cell_group", "in_situ_contribution", "log2_enrichment", "padj"))})
            elif et in ("sc_summary", "sc_celltype_expression", "sc_replication"):
                single_cell_records.append({"evidence_id": ev["evidence_id"], "type": et, "source": ev["source"], "data": keep(ev, (
                    "tissue", "groups", "tumor_vs_pt", "cell_group", "cell_ontology", "pct_expressing", "mean_lognorm", "share_of_tumor_transcripts",
                    "cpm_share", "n_cells", "n_donors"))})

        # Load optional lightweight coordinate assets (e.g. spatial_coords.json / umap_coords.json) if declared in manifest
        optional_coords: dict[str, Any] = {}
        for asset in self.manifest.optional_assets:
            fp = self.pkg_dir / asset.filename
            if fp.exists() and fp.suffix.lower() == ".json":
                try:
                    raw = json.loads(fp.read_text(encoding="utf-8"))
                    if isinstance(raw, dict):
                        gene_key = node["name"].upper()
                        if gene_key in raw:
                            optional_coords[asset.filename] = raw[gene_key]
                        elif node["name"] in raw:
                            optional_coords[asset.filename] = raw[node["name"]]
                except Exception:
                    continue

        expression_series.sort(key=lambda r: (evidence_priority(r["type"]), str(r["layer"]), str(r["cohort"]), r["evidence_id"]))
        return {
            "found": True,
            "atlas_id": self.manifest.atlas_id,
            "atlas_version": self.manifest.version,
            "disease": self.manifest.disease,
            "contrast_label": self.manifest.contrast_label,
            "gene": node["name"],
            "node_id": node["id"],
            "expression_by_cohort": expression_series,
            "composition_or_purity": composition_or_purity,
            "genetics_and_dependency": genetics_and_dependency,
            "safety_and_drugs": safety_and_drugs,
            "spatial": spatial_records,
            "single_cell": single_cell_records,
            "optional_assets": optional_coords,
            "total_evidence_records": len(evs),
        }

    def _load_bm25(self) -> tuple[list[dict[str, Any]], BM25Okapi | None]:
        if self._chunks is None:
            chunks_path = self.pkg_dir / "chunks.json"
            if chunks_path.exists():
                self._chunks = json.loads(chunks_path.read_text(encoding="utf-8"))
            else:
                self._chunks = []
            if self._chunks:
                corpus = [_tokenize(f"{c.get('title', '')} {c.get('gene', '')} {c.get('text', '')} {c.get('source', '')}")
                          for c in self._chunks]
                self._bm25 = BM25Okapi(corpus)
        return self._chunks, self._bm25

    def retrieve(self, query: str, limit: int = 12) -> list[RetrievedEvidence]:
        """Deterministic offline retrieval combining explicit EV IDs, prioritized entity lookup, cohorts, and BM25."""
        found: dict[str, RetrievedEvidence] = {}

        # 1. Explicit evidence IDs mentioned in the question
        explicit_ids = _EVIDENCE_ID_RE.findall(query)
        if explicit_ids:
            for ev in self.get_evidence(explicit_ids):
                found[ev["evidence_id"]] = self.to_retrieved(ev)
            if not found:
                return []

        # 2. Direct entity/gene/pathway/drug/protein/pocket resolution from tokens (prioritized multi-omic order)
        raw_tokens = re.findall(r"[A-Za-z][A-Za-z0-9_-]{1,20}", query)
        candidates = []
        for tok in raw_tokens:
            low = tok.lower()
            if low in _STOPWORDS:
                continue
            if tok.isupper() or "_" in tok or any(ch.isdigit() for ch in tok) or len(tok) >= 4:
                candidates.append(tok)
        for tok in dict.fromkeys(candidates):
            node = self.resolve(tok)
            if node and node["type"] in ("Gene", "Drug", "Pathway", "Protein", "Pocket"):
                for ev in self.evidence_for(node["id"], limit=limit):
                    found.setdefault(ev["evidence_id"], self.to_retrieved(ev))
                    if len(found) >= limit:
                        break
            if len(found) >= limit:
                break

        # 3. Cohort/provenance questions
        if len(found) < limit and re.search(r"\b(cohorts?|datasets?|provenance|version)\b", query, re.I):
            for rec in self.list_cohorts()[:limit]:
                found.setdefault(rec.evidence_id, rec)
                if len(found) >= limit:
                    break

        # 4. BM25 over package chunks (maps back to verified evidence_ids in kg.sqlite)
        if len(found) < limit:
            chunks, bm25 = self._load_bm25()
            q_toks = [t for t in _tokenize(query) if t not in _STOPWORDS]
            if chunks and bm25 and q_toks:
                scores = bm25.get_scores(q_toks)
                order = sorted(range(len(scores)), key=lambda i: scores[i], reverse=True)
                ev_ids = [chunks[i]["evidence_id"] for i in order[:limit * 2] if scores[i] > 0.0 and chunks[i].get("evidence_id")]
                if ev_ids:
                    for ev in self.get_evidence(ev_ids):
                        found.setdefault(ev["evidence_id"], self.to_retrieved(ev))
                        if len(found) >= limit:
                            break

        return list(found.values())[:limit]
