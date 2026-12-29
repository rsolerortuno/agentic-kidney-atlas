"""Deterministic claim verification against an installed ccRCC package: the native verifier of this repository (ccrcc.verify.Verifier, with its semantic checks and the cohort-scope guard) reading the package instead of the working graph."""
from __future__ import annotations

from .. import verify as cc_verify
from .contracts import CitationRef, ClaimVerification, DraftClaim
from .store import ReadOnlyAtlasStore


def verify_claims_against_store(
    claims: list[DraftClaim],
    store: ReadOnlyAtlasStore,
    retrieved: list | None = None,
) -> tuple[list[ClaimVerification], list[CitationRef], list[str]]:
    """Verify claims deterministically against the active read-only package (the MCP tool `verify_claims`)."""
    retrieved_map = {e.evidence_id: e for e in retrieved} if retrieved is not None else None
    verifier = cc_verify.Verifier(store=store, semantic_check=True)  # type: ignore[arg-type]
    orig_resolve = cc_verify.resolve_gene

    claims_out: list[ClaimVerification] = []
    citations_map: dict[str, CitationRef] = {}
    errors_all: list[str] = []

    for idx, claim in enumerate(claims):
        c_errors: list[str] = []
        if retrieved_map is not None:
            missing_in_pkg = [eid for eid in claim.evidence_ids if eid not in retrieved_map]
            if missing_in_pkg:
                chk = store.check_evidence_ids(missing_in_pkg)
                if chk["invalid"]:
                    c_errors.append(
                        f"claim[{idx}]: nonexistent evidence_ids in {store.manifest.atlas_id}@{store.manifest.version}: {chk['invalid']}"
                    )
                else:
                    c_errors.append(f"claim[{idx}]: evidence_ids not in retrieved context: {missing_in_pkg}")
            valid_ids = [eid for eid in claim.evidence_ids if eid in retrieved_map]
        else:
            chk = store.check_evidence_ids(claim.evidence_ids)
            missing_in_pkg = chk["invalid"]
            if missing_in_pkg:
                c_errors.append(
                    f"claim[{idx}]: nonexistent evidence_ids in {store.manifest.atlas_id}@{store.manifest.version}: {missing_in_pkg}"
                )
            valid_ids = chk["valid"]

        stmt_dict: dict = {"gene": claim.gene, "statement": claim.statement, "evidence_ids": valid_ids}
        if claim.numeric_claims:
            stmt_dict["numeric_claims"] = claim.numeric_claims
        if claim.gene and (resolved_node := store.resolve(claim.gene)):
            canonical_name = resolved_node["name"]
            cc_verify.resolve_gene = lambda g, _c=canonical_name, _q=claim.gene: _c if g == _q else ((n := store.resolve(g))["name"] if n else g)  # type: ignore[assignment]
        try:
            ok, log = verifier.check_statement(stmt_dict)
        finally:
            cc_verify.resolve_gene = orig_resolve

        if log.get("nonexistent"):
            c_errors.append(f"claim[{idx}]: nonexistent ids {log['nonexistent']}")
        if log.get("not_linked_to_gene"):
            c_errors.append(f"claim[{idx}]: evidence not linked to gene {claim.gene}: {log['not_linked_to_gene']}")
        if log.get("unmatched_numbers"):
            c_errors.append(f"claim[{idx}]: unmatched numbers {log['unmatched_numbers']}")
        if log.get("direction_contradiction"):
            c_errors.append(f"claim[{idx}]: direction contradiction ({log['direction_contradiction']})")
        if log.get("numeric_binding_errors"):
            c_errors.append(f"claim[{idx}]: numeric binding errors {log['numeric_binding_errors']}")
        if log.get("scope_mismatch"):
            c_errors.append(f"claim[{idx}]: cohort scope mismatch ({log['scope_mismatch']})")
        if log.get("stale_evidence"):
            c_errors.append(f"claim[{idx}]: stale evidence {log['stale_evidence']}")
        if log.get("uncited_drugs"):
            c_errors.append(f"claim[{idx}]: uncited drugs {log['uncited_drugs']}")
        if ok is None and not c_errors:
            c_errors.append(f"claim[{idx}]: rejected by deterministic verifier")

        citations_ok = bool(valid_ids) and not missing_in_pkg and not log.get("nonexistent") and not log.get("not_linked_to_gene")
        numbers_ok = not log.get("unmatched_numbers") and not log.get("numeric_binding_errors")
        direction_ok = not log.get("direction_contradiction")

        claims_out.append(
            ClaimVerification(
                statement=claim.statement,
                gene=claim.gene,
                evidence_ids=valid_ids if citations_ok else [],
                citations_verified=citations_ok,
                numbers_checked=numbers_ok,
                direction_checked=direction_ok,
                interpretation_pending_review=True,
                errors=c_errors,
            )
        )
        errors_all.extend(c_errors)
        if citations_ok and not c_errors:
            ev_lookup = retrieved_map if retrieved_map is not None else {
                r["evidence_id"]: store.to_retrieved(r) for r in store.get_evidence(valid_ids)
            }
            for eid in valid_ids:
                ev = ev_lookup[eid]
                citations_map.setdefault(
                    eid,
                    CitationRef(
                        evidence_id=eid,
                        atlas_id=store.manifest.atlas_id,
                        atlas_version=store.manifest.version,
                        source=ev.source,
                        type=ev.type,
                        verified_in_package=True,
                        excerpt=ev.excerpt,
                    ),
                )
    return claims_out, list(citations_map.values()), errors_all
