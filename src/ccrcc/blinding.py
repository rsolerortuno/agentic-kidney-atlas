"""Epistemic blinding (arXiv:2604.06013) for separating data-driven discovery from gene-name prior knowledge. Port of the colitis module
(ucatlas.blinding, M22 with the drug M37 and gene-family M48 options): the engine and its zero-leak audits, written for the ccRCC data.

Deterministically maps HGNC genes, previous/alias symbols and protein names to opaque identifiers (`GENE_00001`, ...) inside MCP tool
responses (`mcp_servers/common.py::clean()`) ONLY when `ATLAS_BLINDING_MAP` is set; the tool inputs are decoded back by `canonical_gene()`.
The reverse map is kept outside the run folder (`data/blinding/seed_<seed>/map.json`) and no MCP tool can read it.

Scope: the five numerical specialists (`agente-omico`, `agente-celular`, `agente-vias`, `agente-externo`, `agente-aplicado`).
`agente-literatura` is excluded because verbatim abstract quotes name the gene and redacting them would break the literal check.
What is not in this port: the scoring of blinded runs (it needs runs, which are made in the Block 18 repetition on the new structure).
Pathway and transcription-factor names that equal a gene alias (VEGF, EGFR, p53) are blinded like any other token, as in the colitis module.

  uv run python -m ccrcc.blinding --prepare [--seed 42] [--blind-drugs] [--include-gene-family]    # build the map and run the zero-leak audits
"""
from __future__ import annotations

import argparse
import json
import os
import random
import re
import sqlite3
from datetime import datetime, timezone
from functools import lru_cache
from pathlib import Path
from typing import Any

import pandas as pd

from .paths import GRAPH_DB, PROCESSED, RAW, ROOT

BLINDING_DIR = ROOT / "data" / "blinding"
OPAQUE_RE = re.compile(r"\bGENE_\d{4,6}\b")
OPAQUE_DRUG_RE = re.compile(r"\bDRUG_\d{4,6}\b")
EV_ID_RE = re.compile(r"EV:[A-Za-z0-9_]+:[0-9a-f]{6,16}")
CHEMBL_URL_RE = re.compile(r"https?://[^\s\"']*/drug/CHEMBL\d+", re.I)
CHEMBL_ID_RE = re.compile(r"\bCHEMBL\d+\b", re.I)

# Gene-bearing dictionary keys whose string values are mapped directly when matching a gene symbol or alias
GENE_KEYS = {"gene", "symbol", "target", "ligand", "receptor", "a", "b", "subject", "object"}
DRUG_KEYS = {"drug", "drugs", "compound", "compounds", "names", "drug_names", "known_drugs", "inhibitors"}
SKIP_KEYS = {"evidence_id", "evidence_ids", "url", "ensembl", "accession", "pmid", "doi", "cohort", "dataset", "contrast",
             "site", "unit", "method"}     # a phosphosite residue (S164), a unit (TMT log2 ratio) and a test name (paired t-test, BH) are not gene names

# Compounds that name the drugged ccRCC targets: they identify a gene as surely as its symbol does
PILOT_LEAKED_DRUGS: tuple[str, ...] = (
    "sunitinib", "pazopanib", "axitinib", "cabozantinib", "sorafenib", "lenvatinib", "tivozanib", "everolimus", "temsirolimus",
    "belzutifan", "bevacizumab", "nivolumab", "pembrolizumab", "ipilimumab", "atezolizumab", "avelumab", "girentuximab",
    "vorsetuzumab mafodotin", "cusatuzumab",
)

# Protein and common names that the zero-leak gate checks explicitly (the HGNC alias table does not hold all of them)
EXPLICIT_PROTEIN_SYNONYMS: dict[str, list[str]] = {
    "CA9": ["CAIX", "carbonic anhydrase IX", "carbonic anhydrase 9", "G250"],
    "CD70": ["CD27L", "CD27 ligand", "TNFSF7"],
    "ENPP3": ["CD203c", "PDNP3"],
    "EPAS1": ["HIF-2alpha", "HIF2A", "HIF-2a", "HIF2 alpha"],
    "HIF1A": ["HIF-1alpha", "HIF1 alpha", "HIF-1a"],
    "VEGFA": ["VEGF", "VEGF-A"],
    "KDR": ["VEGFR2", "VEGFR-2", "FLK1"],
    "MTOR": ["mTOR", "FRAP1"],
    "PDCD1": ["PD-1", "PD1", "CD279"],
    "CD274": ["PD-L1", "PDL1", "B7-H1", "CD274 molecule"],
    "CTLA4": ["CTLA-4", "CD152"],
    "LAG3": ["LAG-3", "CD223"],
    "NNMT": ["nicotinamide N-methyltransferase"],
    "TYMP": ["thymidine phosphorylase", "ECGF1"],
}

# Short common English or scientific words that happen to be HGNC aliases and must NOT be scrubbed in prose
PROSE_STOPWORDS = {
    "A", "I", "IN", "IS", "IT", "NO", "OF", "ON", "OR", "TO", "UP", "AS", "AT", "BE", "BY", "DO", "GO", "IF",
    "ALL", "AND", "ARE", "BUT", "CAN", "FOR", "HAS", "LOW", "MAP", "MAX", "MIN", "NOT", "NOW", "ONE", "OUT",
    "PER", "SET", "THE", "TOP", "TWO", "WAS", "WHO", "HIGH", "CELL", "GENE", "DATA", "RISK", "ROLE", "TYPE",
    "RANK", "SITE", "FOLD", "DRUG", "TEST", "MEAN", "LINE", "TIME", "STEP", "PASS", "FAIL", "TRUE", "NONE",
    "OPEN", "FULL", "SAME", "ONLY", "MOST", "MORE", "LESS", "THAN", "WITH", "FROM", "THAT", "THIS", "HAVE",
    "BEEN", "WERE", "WILL", "INTO", "OVER", "ALSO", "BOTH", "EACH", "SOME", "SUCH", "VERY", "WELL", "DOWN",
    "COHORT", "KIDNEY", "TUMOR", "TUMOUR", "NORMAL", "SIGNAL", "TISSUE", "TARGET", "PROTEIN", "PATHWAY", "RENAL",
    # abbreviations of this atlas that are also HGNC aliases (found by rewriting the strings of the v4 graph): statistics, assays, datasets
    "TMT", "BH", "LFC", "OS", "RCC", "HR", "CI", "SE", "MR", "ADC", "MRI", "CT", "KO", "NES", "PRISM", "TF", "DC", "NA",
}

BLINDED_SPECIALISTS = ("agente-omico", "agente-celular", "agente-vias", "agente-externo", "agente-aplicado")
FAMILY_SAFE_ACRONYMS = {"RNA", "DNA", "ATP", "GTP", "NAD", "NADH", "MHC", "TNF", "FERM", "SH2", "IGG", "IGA", "HLA"}


def _load_drug_literature_names(path: Path | None = None) -> set[str]:
    """Drug names of a curated drug-literature file, if the repository has one (ccRCC has none: the set is then empty)."""
    p = path or (ROOT / "data" / "drug_literature.json")
    names: set[str] = set()
    if not p.exists():
        return names
    try:
        for rec in json.loads(p.read_text(encoding="utf-8")).get("records", []):
            if rec.get("drug"):
                names.add(str(rec["drug"]).strip())
            names.update(str(x).strip() for x in (rec.get("names") or []) if x)
    except Exception:
        pass
    return names


def _scrub_gene_family(symbol: str, raw_group: str | None, approved_genes: set[str]) -> str | None:
    """A clean HGNC gene_group family label guaranteed not to leak the gene's own or exact member symbols."""
    if not isinstance(raw_group, str) or not raw_group.strip():
        return None
    kept: list[str] = []
    sym_pat = re.compile(rf"(?<![A-Za-z0-9]){re.escape(symbol)}(?![A-Za-z0-9])", re.I)
    for part in raw_group.split("|"):
        p = part.strip()
        if not p or sym_pat.search(p):
            continue
        caps = [t for t in re.findall(r"\b[A-Z][A-Z0-9]{2,}\b", p) if t in approved_genes and t not in FAMILY_SAFE_ACRONYMS]
        if caps:
            continue
        kept.append(p)
    return " | ".join(kept) if kept else None


def build_blinding_map(*, seed: int = 42, out_path: Path | None = None, hgnc_path: Path | None = None, extra_genes: list[str] | None = None,
                       blind_drugs: bool = False, extra_drugs: list[str] | None = None, drug_lit_path: Path | None = None,
                       include_gene_family: bool = False) -> dict[str, Any]:
    """Deterministic seeded opaque gene map (plus optional drug map and HGNC gene_family labels), written outside the run folder."""
    hg_file = hgnc_path or (RAW / "hgnc_complete_set.txt")
    approved_genes: set[str] = set()
    alias_to_gene: dict[str, str] = {}
    ambiguous: set[str] = set()
    protein_terms: dict[str, str] = {}
    raw_gene_groups: dict[str, str] = {}

    if hg_file.exists():
        cols = ["symbol", "prev_symbol", "alias_symbol", "name"] + (["gene_group"] if include_gene_family else [])
        hg = pd.read_csv(hg_file, sep="\t", usecols=cols, dtype=str)
        for row in hg.itertuples(index=False):
            sym = str(row.symbol or "").strip().upper()
            if not sym:
                continue
            approved_genes.add(sym)
            if include_gene_family:
                gg = getattr(row, "gene_group", None)
                if isinstance(gg, str) and gg.strip():
                    raw_gene_groups[sym] = gg.strip()
            for col_val in (row.prev_symbol, row.alias_symbol):
                if isinstance(col_val, str) and col_val:
                    for tok in col_val.split("|"):
                        tu = tok.strip().upper()
                        if not tu or tu == sym:
                            continue
                        if tu in alias_to_gene and alias_to_gene[tu] != sym:
                            ambiguous.add(tu)
                        else:
                            alias_to_gene[tu] = sym
            pname = str(row.name or "").strip()
            if len(pname) >= 6:
                protein_terms[pname] = sym
        for a in ambiguous:
            alias_to_gene.pop(a, None)

    approved_genes.update(g.strip().upper() for g in (extra_genes or []))
    approved_genes.update(EXPLICIT_PROTEIN_SYNONYMS)

    smp = PROCESSED / "symbol_map.parquet"                       # dataset-era symbols, when the workspace has the table
    if smp.exists():
        sm = pd.read_parquet(smp).dropna(subset=["symbol"])
        for ds, sym in zip(sm["dataset_symbol"], sm["symbol"]):
            dsu, symu = str(ds).strip().upper(), str(sym).strip().upper()
            if symu in approved_genes and dsu and dsu != symu:
                alias_to_gene[dsu] = symu

    shuffled = sorted(approved_genes)
    random.Random(seed).shuffle(shuffled)
    gene_to_opaque = {g: f"GENE_{i:05d}" for i, g in enumerate(shuffled, start=1)}
    opaque_to_gene = {v: k for k, v in gene_to_opaque.items()}

    alias_to_opaque: dict[str, str] = dict(gene_to_opaque)
    for al, sym in alias_to_gene.items():
        if sym in gene_to_opaque and al not in alias_to_opaque:
            alias_to_opaque[al] = gene_to_opaque[sym]
    for sym, syns in EXPLICIT_PROTEIN_SYNONYMS.items():
        if sym in gene_to_opaque:
            for s in syns:
                alias_to_opaque[s.upper()] = gene_to_opaque[sym]
                protein_terms[s] = sym

    protein_name_to_opaque = {pn: gene_to_opaque[sym] for pn, sym in protein_terms.items()
                              if sym in gene_to_opaque and pn.upper() not in PROSE_STOPWORDS}

    drug_to_opaque: dict[str, str] = {}
    opaque_to_drug: dict[str, str] = {}
    if blind_drugs:
        raw_drugs: set[str] = set(PILOT_LEAKED_DRUGS) | _load_drug_literature_names(drug_lit_path)
        raw_drugs.update(str(d).strip() for d in (extra_drugs or []) if d and str(d).strip())
        if GRAPH_DB.exists() and GRAPH_DB.stat().st_size > 0:
            try:
                conn = sqlite3.connect(f"file:{GRAPH_DB}?mode=ro", uri=True)
                for (dn,) in conn.execute("SELECT name FROM nodes WHERE type = 'Drug'"):
                    if dn and str(dn).strip():
                        raw_drugs.add(str(dn).strip())
                for (props_raw,) in conn.execute("SELECT props FROM evidence WHERE type IN ('open_targets_drug', 'prism_response')"):
                    dd = json.loads(props_raw)
                    for key in ("drug", "compound"):
                        if dd.get(key):
                            raw_drugs.add(str(dd[key]).strip())
                    raw_drugs.update(str(x).strip() for x in (dd.get("names") or []) if x)
                    for k, v in dd.items():
                        if k.endswith("_drugs") and isinstance(v, list):
                            raw_drugs.update(str(x).strip() for x in v if x)
                conn.close()
            except Exception:
                pass
        norm_drugs: dict[str, str] = {}
        for d in sorted(raw_drugs):
            key = d.strip().lower()
            if len(key) < 3 or key.upper() in PROSE_STOPWORDS or key in {"placebo", "control", "none", "nan"}:
                continue
            norm_drugs.setdefault(key, d.strip())
        shuffled_drugs = sorted(norm_drugs)
        random.Random(seed + 10007).shuffle(shuffled_drugs)       # a derived seed keeps gene_to_opaque identical to blind_drugs=False
        drug_to_opaque = {k: f"DRUG_{i:04d}" for i, k in enumerate(shuffled_drugs, start=1)}
        opaque_to_drug = {op: norm_drugs[k] for k, op in drug_to_opaque.items()}

    opaque_to_family: dict[str, str] = {}
    if include_gene_family:
        for sym, raw_grp in raw_gene_groups.items():
            op = gene_to_opaque.get(sym)
            fam = _scrub_gene_family(sym, raw_grp, approved_genes) if op else None
            if fam:
                opaque_to_family[op] = fam

    payload = {
        "schema_version": "1.2" if include_gene_family else ("1.1" if blind_drugs else "1.0"),
        "seed": seed, "blind_drugs": bool(blind_drugs), "include_gene_family": bool(include_gene_family),
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "blinded_specialists": list(BLINDED_SPECIALISTS),
        "excluded_specialists": ["agente-literatura (verbatim abstract quotes cannot be scrubbed without breaking the literal check)"],
        "n_genes": len(gene_to_opaque), "n_aliases": len(alias_to_opaque), "n_protein_terms": len(protein_name_to_opaque),
        "n_drugs": len(drug_to_opaque), "n_gene_families": len(opaque_to_family),
        "gene_to_opaque": gene_to_opaque, "opaque_to_gene": opaque_to_gene, "alias_to_opaque": alias_to_opaque,
        "protein_name_to_opaque": protein_name_to_opaque, "drug_to_opaque": drug_to_opaque, "opaque_to_drug": opaque_to_drug,
        "opaque_to_family": opaque_to_family,
    }
    if out_path is not None:
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(json.dumps(payload, indent=1), encoding="utf-8")
    return payload


class Blinder:
    """Fast deterministic scrubber and unblinder loaded from an out-of-band map."""

    def __init__(self, map_data: dict[str, Any]):
        self.seed = map_data.get("seed")
        self.blind_drugs: bool = bool(map_data.get("blind_drugs") or map_data.get("drug_to_opaque"))
        self.include_gene_family: bool = bool(map_data.get("include_gene_family"))
        self.gene_to_opaque: dict[str, str] = map_data["gene_to_opaque"]
        self.opaque_to_gene: dict[str, str] = map_data["opaque_to_gene"]
        self.alias_to_opaque: dict[str, str] = {k.upper(): v for k, v in map_data.get("alias_to_opaque", {}).items()}
        self.protein_to_opaque: dict[str, str] = {k.lower(): v for k, v in map_data.get("protein_name_to_opaque", {}).items()}
        self.drug_to_opaque: dict[str, str] = {k.lower(): v for k, v in map_data.get("drug_to_opaque", {}).items()}
        self.opaque_to_drug: dict[str, str] = dict(map_data.get("opaque_to_drug", {}))
        self.opaque_to_family: dict[str, str] = dict(map_data.get("opaque_to_family", {}))
        self._explicit_lower: dict[str, str] = {k: op for k, op in self.protein_to_opaque.items() if len(k) >= 3 and k.upper() not in PROSE_STOPWORDS}
        listed: set[str] = set()
        for sym, syns in EXPLICIT_PROTEIN_SYNONYMS.items():
            op = self.gene_to_opaque.get(sym)
            if op:
                for s in syns:
                    self._explicit_lower[s.lower()] = op
                    listed.add(s.lower())
        multi_drug_terms = sorted({t for t in self.drug_to_opaque if (" " in t or "/" in t or "(" in t or "-" in t)}, key=len, reverse=True)
        self._drug_phrase_re = (re.compile(r"(?<![A-Za-z0-9])(" + "|".join(re.escape(t) for t in multi_drug_terms) + r")(?![A-Za-z0-9])", re.I)
                                if multi_drug_terms else None)
        phrase_terms = sorted({t for t in self._explicit_lower if (" " in t or "-" in t or t in listed)}, key=len, reverse=True)
        self._phrase_re = (re.compile(r"(?<![A-Za-z0-9])(" + "|".join(re.escape(t) for t in phrase_terms) + r")(?![A-Za-z0-9])", re.I)
                           if phrase_terms else None)
        # a word may carry hyphens and underscores (SERPINB5-mediated, IL6_HUMAN): such a token is scrubbed part by part
        self._token_re = re.compile(r"(?<![A-Za-z0-9_])([A-Za-z][A-Za-z0-9_\-]{1,40})(?![A-Za-z0-9_])")

    def decode_gene(self, symbol: str) -> str | None:
        return self.opaque_to_gene.get((symbol or "").strip().upper())

    def encode_gene(self, symbol: str) -> str:
        s = (symbol or "").strip().upper()
        return self.gene_to_opaque.get(s) or self.alias_to_opaque.get(s) or symbol

    def encode_drug(self, name: str) -> str:
        return self.drug_to_opaque.get((name or "").strip().lower()) or name

    def decode_drug(self, opaque_id: str) -> str | None:
        return self.opaque_to_drug.get((opaque_id or "").strip().upper())

    def _blind_word(self, raw: str) -> str:
        """One word: the opaque id when it names a gene, a protein or a drug, the word itself otherwise."""
        up, low = raw.upper(), raw.lower()
        if up.startswith(("GENE_", "DRUG_", "__EVHOLD_")) or up in PROSE_STOPWORDS:
            return raw
        if self.blind_drugs and low in self.drug_to_opaque:
            return self.drug_to_opaque[low]
        if up in self.alias_to_opaque:                             # exact approved, previous or alias symbol (plain lowercase words stay)
            if raw.islower() and low not in self._explicit_lower:
                return raw
            return self.alias_to_opaque[up]
        if low in self._explicit_lower:
            return self._explicit_lower[low]
        return raw

    def _blind_token(self, raw: str) -> str:
        out = self._blind_word(raw)
        if out != raw or not ("-" in raw or "_" in raw) or raw.upper().startswith(("GENE_", "DRUG_", "__EVHOLD_")):
            return out
        parts = re.split(r"([-_])", raw)                           # SERPINB5-mediated, IL6_HUMAN: each part is a word of its own
        return "".join(p if p in ("-", "_") or len(p) < 2 else self._blind_word(p) for p in parts)

    def blind_text(self, text: str) -> str:
        if not text:
            return text
        ev_tokens: list[str] = []                                  # evidence ids are protected from any token rewrite

        def _hold_ev(m: re.Match) -> str:
            ev_tokens.append(m.group(0))
            return f"__EVHOLD_{len(ev_tokens) - 1}__"
        s = EV_ID_RE.sub(_hold_ev, text)
        if self.blind_drugs:
            s = CHEMBL_URL_RE.sub("https://platform.opentargets.org/drug/REDACTED", s)
            s = CHEMBL_ID_RE.sub("CHEMBL_REDACTED", s)
            if self._drug_phrase_re is not None:
                s = self._drug_phrase_re.sub(lambda m: self.drug_to_opaque.get(m.group(1).lower(), m.group(0)), s)
        if self._phrase_re is not None:
            s = self._phrase_re.sub(lambda m: self._explicit_lower.get(m.group(1).lower(), m.group(0)), s)

        s = self._token_re.sub(lambda m: self._blind_token(m.group(1)), s)
        for idx, tok in enumerate(ev_tokens):
            s = s.replace(f"__EVHOLD_{idx}__", tok)
        return s

    def blind_obj(self, obj: Any, *, key_hint: str | None = None) -> Any:
        if isinstance(obj, dict):
            out = {}
            for k, v in obj.items():
                new_k = self.blind_text(k) if (self.blind_drugs and key_hint == "arms" and isinstance(k, str)) else k
                out[new_k] = self.blind_obj(v, key_hint=k)
            if self.include_gene_family and "gene_family" not in out:
                for gk in ("gene", "symbol", "target"):
                    gv = out.get(gk)
                    if isinstance(gv, str) and gv in self.opaque_to_family:
                        out["gene_family"] = self.opaque_to_family[gv]
                        break
            return out
        if isinstance(obj, list):
            return [self.blind_obj(v, key_hint=key_hint) for v in obj]
        if isinstance(obj, str):
            if self.blind_drugs and key_hint == "url":
                return CHEMBL_URL_RE.sub("https://platform.opentargets.org/drug/REDACTED", obj)
            if key_hint in SKIP_KEYS or EV_ID_RE.fullmatch(obj.strip()):
                return obj
            if self.blind_drugs and key_hint in DRUG_KEYS and obj.strip().lower() in self.drug_to_opaque:
                return self.drug_to_opaque[obj.strip().lower()]
            if key_hint in GENE_KEYS:
                up = obj.strip().upper()
                if up in self.alias_to_opaque:
                    return self.alias_to_opaque[up]
                if obj.strip().lower() in self._explicit_lower:
                    return self._explicit_lower[obj.strip().lower()]
            return self.blind_text(obj)
        return obj

    def unblind_text(self, text: str) -> str:
        if not text:
            return text
        s = OPAQUE_RE.sub(lambda m: self.opaque_to_gene.get(m.group(0), m.group(0)), text)
        if self.opaque_to_drug:
            s = OPAQUE_DRUG_RE.sub(lambda m: self.opaque_to_drug.get(m.group(0), m.group(0)), s)
        return s

    def unblind_obj(self, obj: Any) -> Any:
        if isinstance(obj, dict):
            return {self.unblind_text(k) if isinstance(k, str) else k: self.unblind_obj(v) for k, v in obj.items()}
        if isinstance(obj, list):
            return [self.unblind_obj(v) for v in obj]
        if isinstance(obj, str):
            return self.unblind_text(obj)
        return obj


@lru_cache(maxsize=4)
def _load_blinder(map_path_str: str) -> Blinder:
    return Blinder(json.loads(Path(map_path_str).read_text(encoding="utf-8")))


def active_blinder() -> Blinder | None:
    p = os.environ.get("ATLAS_BLINDING_MAP")
    return _load_blinder(p) if p else None


def decode_gene_if_active(symbol: str) -> str | None:
    b = active_blinder()
    return b.decode_gene(symbol) if b else None


def blind_if_active(obj: Any) -> Any:
    b = active_blinder()
    return b.blind_obj(obj) if b else obj


def _leaks(blob: str, terms) -> list[str]:
    return [t for t in terms if re.search(rf"(?<![A-Za-z0-9]){re.escape(t)}(?![A-Za-z0-9])", blob, re.I)]


def audit_known_leaks(blinder: Blinder) -> dict[str, Any]:
    """Deterministic zero-leak check across tricky ccRCC aliases and protein names."""
    ev = "EV:omics_de:abc123def456"
    probes = [
        ("CA9", "CAIX", {"gene": "CAIX", "protein_name": "carbonic anhydrase IX", "statement": f"CAIX (G250 / CA9) rises log2FC 6.3 [{ev}]."}),
        ("EPAS1", "HIF-2alpha", {"gene": "EPAS1", "statement": f"HIF-2alpha (EPAS1, HIF2A) is more active in the tumour [{ev}]."}),
        ("CD274", "PD-L1", {"gene": "CD274", "statement": f"PD-L1 (B7-H1, CD274) log2FC 1.2 [{ev}]."}),
        ("PDCD1", "PD-1", {"gene": "PD-1", "statement": f"PD-1 (PDCD1, CD279) is immune-cell expressed [{ev}]."}),
        ("VEGFA", "VEGF", {"gene": "VEGFA", "statement": f"VEGF-A (VEGF, VEGFA) rises log2FC 4.0 [{ev}]."}),
    ]
    forbidden = ["CAIX", "carbonic anhydrase IX", "G250", "CA9", "HIF-2alpha", "HIF2A", "EPAS1", "PD-L1", "B7-H1", "CD274", "PD-1", "PDCD1", "CD279",
                 "VEGF-A", "VEGFA"]
    leaks = []
    for canonical, alias, payload in probes:
        blinded = blinder.blind_obj(payload)
        blob = json.dumps(blinded)
        for term in _leaks(blob, forbidden):
            leaks.append({"probe": canonical, "alias": alias, "leaked_term": term, "blinded": blinded})
        if ev not in blob:
            leaks.append({"probe": canonical, "error": "evidence_id corrupted"})
    return {"probes_checked": len(probes), "leaks_found": len(leaks), "leaks": leaks, "passed": len(leaks) == 0}


def audit_drug_leaks(blinder: Blinder, *, drug_lit_path: Path | None = None) -> dict[str, Any]:
    """Zero-leak check across the pilot drug names and every drug of the drug-literature file, if any."""
    drugs = sorted(set(PILOT_LEAKED_DRUGS) | _load_drug_literature_names(drug_lit_path), key=str.lower)
    leaks: list[dict[str, Any]] = []
    for drug in drugs:
        payload = {"gene": "CA9", "drug": drug, "drugs": [drug], "url": "https://platform.opentargets.org/drug/CHEMBL279785",
                   "evidence_id": "EV:open_targets_drug:abc123def456", "arms": {drug: {"hr": 0.42, "padj": 0.01}},
                   "summary": f"Target is modulated by {drug} (phase 2 trial) [EV:open_targets_drug:abc123def456]."}
        blinded = blinder.blind_obj(payload)
        blob = json.dumps(blinded)
        if _leaks(blob, [drug]):
            leaks.append({"drug": drug, "blinded": blinded})
        if "CHEMBL279785" in blob:
            leaks.append({"drug": drug, "error": "CHEMBL URL leaked"})
        if "EV:open_targets_drug:abc123def456" not in blob:
            leaks.append({"drug": drug, "error": "evidence_id corrupted"})
    return {"drugs_checked": len(drugs), "leaks_found": len(leaks), "leaks": leaks, "passed": len(leaks) == 0}


def audit_family_leaks(blinder: Blinder) -> dict[str, Any]:
    """Zero-leak check of the HGNC gene_family labels: no exact symbol leaks and family labels attach."""
    probe_genes = ["CA9", "CD70", "VEGFA", "KDR", "MTOR", "PDCD1", "CD274", "NNMT", "ENPP3", "HIF1A", "EPAS1", "CTLA4", "LAG3", "TYMP"]
    leaks: list[dict[str, Any]] = []
    annotated = 0
    for g in probe_genes:
        if g not in blinder.gene_to_opaque:
            continue
        blinded = blinder.blind_obj({"gene": g, "log2fc": 2.5, "evidence_id": "EV:omics_de:abc123def456"})
        fam = blinded.get("gene_family")
        if fam:
            annotated += 1
            if _leaks(fam, [g]):
                leaks.append({"gene": g, "gene_family": fam, "error": "self symbol leaked"})
        if _leaks(json.dumps(blinded), [g]):
            leaks.append({"gene": g, "blinded": blinded, "error": "gene symbol leaked in blinded payload"})
    return {"genes_checked": len(probe_genes), "genes_annotated_with_family": annotated, "leaks_found": len(leaks), "leaks": leaks,
            "passed": len(leaks) == 0 and annotated > 0}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--blind-drugs", action="store_true", help="also pseudonymize drug names (DRUG_XXXX) and redact ChEMBL URLs")
    ap.add_argument("--include-gene-family", action="store_true", help="attach scrubbed HGNC gene_family labels while keeping symbols opaque")
    ap.add_argument("--prepare", action="store_true", help="build the seeded map outside the run folder and run the zero-leak audits")
    ap.add_argument("--map", type=Path, dest="map_path", default=None)
    args = ap.parse_args(argv)
    suffix = "_family" if args.include_gene_family else ("_drugs" if args.blind_drugs else "")
    map_path = args.map_path or (BLINDING_DIR / f"seed_{args.seed}{suffix}" / "map.json")
    if not args.prepare:
        ap.print_help()
        return 0
    payload = build_blinding_map(seed=args.seed, out_path=map_path, blind_drugs=args.blind_drugs, include_gene_family=args.include_gene_family)
    blinder = Blinder(payload)
    audits = {"leak_audit": audit_known_leaks(blinder),
              "drug_leak_audit": audit_drug_leaks(blinder) if args.blind_drugs else None,
              "family_leak_audit": audit_family_leaks(blinder) if args.include_gene_family else None}
    ok = all(a["passed"] for a in audits.values() if a is not None)
    print(json.dumps({"map_path": str(map_path), **{k: payload[k] for k in ("n_genes", "n_aliases", "n_protein_terms", "n_drugs", "n_gene_families")},
                      **audits}, indent=2))
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
