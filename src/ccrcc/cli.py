"""Command line entry point: `uv run ccrcc <command>`.

run-all rebuilds every deterministic artifact from scratch (data -> omics -> clinical/HPA -> M13 extra layers ->
literature tables and validation -> external enrichment -> graph -> cell/structure/discovery layers -> convergence v3,
profiles and sensitivity -> assembly -> semantic verification -> HTML -> validation). LLM steps
(relation extraction, agent analyses, narrative) are not re-run: their saved, verified outputs are reused, and
`claude -p "/report"` (scripts/run_report.ps1) regenerates them.
"""
from __future__ import annotations

import argparse
import json
import shutil
import sys
import time

from .paths import GRAPH_DB, LITERATURE, PROCESSED, RUNS


def _step(name, fn, *a, **kw):
    t0 = time.time()
    print(f"==> {name}", flush=True)
    out = fn(*a, **kw)
    print(f"    done in {time.time() - t0:.0f}s", flush=True)
    return out


def run_all(fresh: bool = True, frozen: bool = True) -> int:
    from .reproducibility import offline_inputs
    if frozen:
        with offline_inputs():
            return _run_all(fresh=fresh, frozen=True)
    return _run_all(fresh=fresh, frozen=False)


def _run_all(fresh: bool = True, frozen: bool = True) -> int:
    from . import download, enrich, integrate, kg_build, literature, omics
    from .assemble import assemble
    from .render import render
    from .verify import verify_agents, verify_final
    from .reproducibility import require_verified

    # Verify the published expectations before deleting any derived artifacts or
    # invoking downloaders that maintain their own mutable cache manifests.
    snapshot = _step("Verify frozen inputs, configuration and dependency lock", require_verified)

    if fresh:
        shutil.rmtree(PROCESSED, ignore_errors=True)
        PROCESSED.mkdir(parents=True)
        GRAPH_DB.unlink(missing_ok=True)
        for f in ("publications.parquet", "annotations.parquet", "chunks.parquet", "relations.parquet"):
            (LITERATURE / f).unlink(missing_ok=True)
    from . import extra_download, kg_layers, layers, safety_clinical
    if not frozen:
        _step("M1 download (verifies sha256 manifest)", download.download_all)
        _step("M11 download single-cell / spatial h5ad (cached)", download.download_singlecell)
        _step("M13 download extra layers (cached)", extra_download.download_extra)
        from . import m16 as m16_dl
        _step("M16 download surfaceome, GTEx proteome, CheckMate 025, PRISM (cached)", m16_dl.download)
    else:
        print("    Frozen reconstruction: downloaders skipped; network access prohibited.", flush=True)
    _step("M2 omics analysis", omics.run)
    # HPA normal tissue + CPTAC grade/stage association: needed by M12 discovery and the v3 biomarker profile.
    # (Before M13 run-all never ran this step, so a clean run failed at M12 unless the files were already there.)
    _step("M12 HPA vital-organ expression + clinical association", safety_clinical.run)
    print("    layers:", {k: v for k, v in _step("M13 extra layers (mutations, cis dosage, DepMap, TCGA, kinases, purity)",
                                               layers.run).items() if k in ("mutations", "tcga", "purity")})
    from . import m16
    print("    M16:", _step("M16 surfaceome, normal-tissue proteome, PRISM drug response", m16.run))
    from . import subtypes, treatment
    print("    treatment:", _step("M15 treatment-response biomarkers (IMmotion150, Choueiri 2016)",
                                  treatment.run)["controls_reproduced"])
    from . import confirmatory
    print("    confirmatory:", _step("Replication in the confirmatory CPTAC cohort", confirmatory.run)["protein"]["replication_rate"])
    _step("M3 literature ingestion (PubTator3, frozen PMID lists)", literature.ingest)
    _step("M3 rebuild extraction batches (deterministic)", literature.write_extraction_batches)
    print("    relations:", _step("M3 validate extracted relations", literature.validate_extractions))
    _step("M5 external enrichment (cached)", enrich.run)
    # Subtype target summaries require the gene universe produced by enrichment.
    _step("M15 genetic subtypes and ccA / ccB", subtypes.run)
    _step("M4 knowledge graph", kg_build.build)
    print("    M13 claims:", _step("M13 load extra layers into the graph", kg_layers.load_layers)["claims_added"])
    from . import discovery, kg_cell_structure, singlecell, spatial, structure
    _step("M11 single-cell cell-type expression", singlecell.run)
    print("    discovery:", {k: v for k, v in _step("M12 target discovery (Europe PMC, Open Targets, UniProt)",
                                                   discovery.run).items() if k in ("pool", "novel", "by_status")})
    _step("M12 single-cell summary for report + discovery shortlist", singlecell.write_summary)
    _step("M11 spatial deconvolution and neighbourhoods", spatial.run)
    _step("M12 spatial section maps for the report", spatial.section_maps)
    from . import spatial_viewer
    print("    viewer:", _step("M15 tissue viewer data (H&E + spots + neighbours)", spatial_viewer.run))
    from . import adc, immune, sc_replication
    _step("M15 second single-cell dataset (Zhang 2021) replication", sc_replication.run)
    _step("M15 ADC / radioligand suitability", adc.run)
    _step("M15 immune microenvironment profile", immune.run)
    _step("M11 AlphaFold models, pockets and structural-context heuristic", structure.run)
    print("    claims:", _step("M11 load cell / structure layers into the graph", kg_cell_structure.load)["claims_added"])
    print("    discovery claims:", _step("M12 load discovery profiles into the graph", discovery.load_graph))
    runs = sorted(p.parent for p in RUNS.glob("[0-9][0-9][0-9][0-9]-[0-9][0-9]-[0-9][0-9]/narrative.json"))
    if not runs:
        print("No saved agent run (runs/<date>/narrative.json). Run scripts/run_report.ps1 first.")
        return 1
    if frozen:
        from .paths import ROOT
        if not snapshot.get("analysis_run"):
            raise RuntimeError("Frozen manifest must select an analysis_run")
        run = ROOT / snapshot["analysis_run"]
    else:
        run = runs[-1]
    _step("convergence v3 + target / biomarker profiles + weight sensitivity", integrate.write, day=run.name)
    from . import kg_applied
    print("    applied claims:", _step("Load treatment, subtype, ADC, immune and replication evidence into the graph",
                                   kg_applied.load_applied))
    print("    agents:", {k: (v.get("kept"), v.get("dropped")) for k, v in
                          _step("verify agents", verify_agents, run)["agents"].items()})
    _step("assemble findings.json", assemble, run)
    rep = _step("verify final", verify_final, run / "findings.json")
    print(f"    statements checked: {rep['statements']} | unsupported claims: {rep['unsupported']}")
    if rep["unsupported"]:
        print("Automatic checks detected failures. Correct the source findings before publishing a report.")
        return 1
    from .evaluate import rebuild_saved_evaluation
    _step("Recompute evaluation from frozen model answers and rebuilt data", rebuild_saved_evaluation, run)
    path = _step("M7 render HTML", render, run / "findings.json")
    from importlib import import_module
    sys.path.insert(0, str(PROCESSED.parents[1] / "scripts"))
    code = import_module("validate_report").main(path)
    return 1 if rep["unsupported"] or code else 0


def main(argv=None) -> int:
    p = argparse.ArgumentParser(prog="ccrcc")
    sub = p.add_subparsers(dest="cmd", required=True)
    ra = sub.add_parser("run-all", help="rebuild everything deterministic from scratch and render the report")
    ra.add_argument("--keep", action="store_true", help="do not delete processed data / graph first")
    ra.add_argument("--allow-network", action="store_true",
                    help="allow source refreshes; this is not frozen reproduction")
    for name in ("download", "omics", "literature", "validate-relations", "enrich", "graph", "integrate", "eval",
                 "singlecell", "spatial", "structure", "cell-graph", "discovery", "layers", "layers-graph",
                 "download-extra", "safety-clinical", "baselines", "treatment", "subtypes", "adc", "immune",
                 "sc-replication", "spatial-viewer", "confirmatory", "applied-graph", "m16", "download-m16"):
        sub.add_parser(name)
    ev = sub.choices["eval"]
    ev.add_argument("--qa", action="store_true", help="also run the known-answer questions with claude -p (compositional v3 by default)")
    ev.add_argument("--qa-v21", action="store_true", help="use preserved structured v2.1 QA benchmark (evals/qa_v2.yaml)")
    ev.add_argument("--qa-legacy", action="store_true", help="use the frozen legacy regex QA benchmark (evals/qa.yaml)")
    ev.add_argument("--answers", help="grade a saved answers JSON instead of calling claude -p")
    ev.add_argument("--answers-model", default="saved answers")
    ev.add_argument("--structured", action="store_true", help="grade --answers with compositional QA v3 (evals/qa_v3.yaml, or v2.1 with --qa-v21)")
    args = p.parse_args(argv)

    if args.cmd == "run-all":
        return run_all(fresh=not args.keep, frozen=not args.allow_network)
    if args.cmd == "download":
        from .download import download_all
        print(json.dumps(download_all(), indent=1))
    elif args.cmd == "omics":
        from .omics import run
        print(json.dumps(run(), indent=1, default=str))
    elif args.cmd == "literature":
        from .literature import ingest, write_extraction_batches
        print(json.dumps(ingest(), indent=1)); print(write_extraction_batches())
    elif args.cmd == "validate-relations":
        from .literature import validate_extractions
        print(json.dumps(validate_extractions(), indent=1))
    elif args.cmd == "enrich":
        from .enrich import run
        print(json.dumps(run(), indent=1))
    elif args.cmd == "graph":
        from .kg_build import build
        print(json.dumps(build(), indent=1))
    elif args.cmd == "singlecell":
        from .singlecell import run
        print(json.dumps(run(), indent=1))
    elif args.cmd == "spatial":
        from .spatial import run
        s = run()
        print(json.dumps({k: v for k, v in s.items() if k != "marker_genes"}, indent=1))
    elif args.cmd == "structure":
        from .structure import run
        print(json.dumps(run(), indent=1))
    elif args.cmd == "discovery":
        from .discovery import run
        print(json.dumps(run(), indent=1))
    elif args.cmd == "cell-graph":
        from .kg_cell_structure import load as load_cs
        print(json.dumps(load_cs(), indent=1))
    elif args.cmd == "download-extra":
        from .extra_download import download_extra
        print(json.dumps(download_extra(), indent=1))
    elif args.cmd == "safety-clinical":
        from .safety_clinical import run
        print(json.dumps(run(), indent=1))
    elif args.cmd == "layers":
        from .layers import run
        print(json.dumps(run(), indent=1, default=float))
    elif args.cmd == "m16":
        from .m16 import run as run_m16
        print(json.dumps(run_m16(), indent=1))
    elif args.cmd == "download-m16":
        from .m16 import download as download_m16
        print(json.dumps(download_m16(), indent=1))
    elif args.cmd == "layers-graph":
        from .kg_layers import load_layers
        print(json.dumps(load_layers(), indent=1))
    elif args.cmd in ("treatment", "subtypes", "adc", "immune", "sc-replication", "spatial-viewer", "confirmatory", "applied-graph"):
        from importlib import import_module
        mod = import_module({"sc-replication": ".sc_replication", "spatial-viewer": ".spatial_viewer",
                                   "applied-graph": ".kg_applied"}.get(
            args.cmd, "." + args.cmd), __package__)
        print(json.dumps((mod.load_applied if args.cmd == "applied-graph" else mod.run)(), indent=1, default=str))
    elif args.cmd == "baselines":
        from .baselines import run
        print(json.dumps(run(), indent=1, default=str))
    elif args.cmd == "integrate":
        from .integrate import write
        print(json.dumps(write(), indent=1))
    elif args.cmd == "eval":
        from .evaluate import EVALS, grade_answers, grade_answers_v2, grade_answers_v3, recall, run_qa, write_results
        from .integrate import compute
        from .outcomes import run as outcome_eval
        rec = recall()
        if args.qa:
            qa = run_qa(structured=not args.qa_legacy, legacy_v21=args.qa_v21)
        elif args.answers:
            if args.structured:
                qa = grade_answers_v2(args.answers, args.answers_model, legacy_v21=True) if args.qa_v21 else grade_answers_v3(args.answers, args.answers_model)
            else:
                qa = grade_answers(args.answers, args.answers_model)
        else:
            qa = None
        if qa is None and (EVALS / "results.json").exists():   # keep the last QA run unless asked to re-run it
            qa = json.loads((EVALS / "results.json").read_text(encoding="utf-8")).get("qa")
        outc = outcome_eval(compute())
        sens_p = PROCESSED / "sensitivity_summary.json"
        sens = json.loads(sens_p.read_text()) if sens_p.exists() else None
        base_p = EVALS / "baselines" / "baselines.json"
        base = json.loads(base_p.read_text(encoding="utf-8")) if base_p.exists() else None
        print(write_results(rec, qa, outc, base, sens))
        print(f"recall@{rec['top_n']}: {rec['recall']:.0%}" + (f" | QA {qa['correct']}/{qa['total']}" if qa else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main())
