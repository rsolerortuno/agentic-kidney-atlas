"""CLI `ccrcc-atlas`: install, update, roll back, remove and check the local ccRCC package, explore it offline and run or configure its read-only MCP server."""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from .mcp_server import CLIENTS, SERVER_NAME, render_mcp_config, run_stdio_server
from .packages import PackageError, PackageManager


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="ccrcc-atlas", description="Read-only ccRCC atlas package manager, offline explorer and MCP server")
    ap.add_argument("--home", type=Path, default=None, help="Package directory (default: ATLAS_HOME, else %%LOCALAPPDATA%%\\agentic-kidney-atlas)")
    sub = ap.add_subparsers(dest="cmd", required=True)

    p_inst = sub.add_parser("install", help="Install a package: demo (synthetic), ccrcc (exported from the local graph) or --source DIR")
    p_inst.add_argument("atlas_id", nargs="?", default="ccrcc", help="demo or ccrcc (default ccrcc)")
    p_inst.add_argument("--source", type=Path, default=None, help="Folder with manifest.json and the package files, or the downloaded package .zip")
    p_inst.add_argument("--version", default=None, help="Expected or generated version")
    p_inst.add_argument("--source-kg", type=Path, default=None, help="kg.sqlite to export (default: this repository's own graph)")
    p_inst.add_argument("--local-full", action="store_true", help="Keep every evidence type, for private local research only (marks the package redistributable=false)")
    p_inst.add_argument("--json", action="store_true", dest="as_json")

    p_upd = sub.add_parser("update", help="Atomically update an installed package")
    p_upd.add_argument("atlas_id", nargs="?", default="ccrcc")
    p_upd.add_argument("--source", type=Path, default=None)
    p_upd.add_argument("--version", default=None)
    p_upd.add_argument("--json", action="store_true", dest="as_json")

    p_rb = sub.add_parser("rollback", help="Return a package to its previous installed version")
    p_rb.add_argument("atlas_id", nargs="?", default="ccrcc")
    p_rb.add_argument("--json", action="store_true", dest="as_json")

    p_rm = sub.add_parser("remove", help="Remove one installed package")
    p_rm.add_argument("atlas_id", nargs="?", default="ccrcc")
    p_rm.add_argument("--json", action="store_true", dest="as_json")

    p_doc = sub.add_parser("doctor", help="Check the installed packages: SHA-256 of every file, read-only opening, schema")
    p_doc.add_argument("--json", action="store_true", dest="as_json")

    p_exp = sub.add_parser("explore", help="Offline evidence explorer (no model, no network)")
    p_exp.add_argument("--atlas", default="ccrcc", help="Installed package id (default ccrcc)")
    p_exp.add_argument("--version", default=None)
    p_exp.add_argument("--id", dest="ev_id", default=None, help="One evidence record by EV:... id")
    p_exp.add_argument("--gene", default=None, help="Evidence linked to a gene")
    p_exp.add_argument("--query", default=None, help="Offline keyword and entity search")
    p_exp.add_argument("--cohorts", action="store_true", help="List the cohorts and datasets of the package")
    p_exp.add_argument("--limit", type=int, default=15)
    p_exp.add_argument("--json", action="store_true", dest="as_json")

    p_mcp = sub.add_parser("mcp", help="Run the read-only MCP stdio server (serve) or print the configuration of a client (config)")
    mcp_sub = p_mcp.add_subparsers(dest="mcp_cmd", required=True)
    mcp_sub.add_parser("serve", help="Run the MCP server over stdio")
    p_cfg = mcp_sub.add_parser("config", help="Print the configuration to paste into a client")
    p_cfg.add_argument("--client", choices=list(CLIENTS), default="generic")
    p_cfg.add_argument("--server-name", default=SERVER_NAME)

    args = ap.parse_args(argv)
    pm = PackageManager(home=args.home)
    try:
        if args.cmd == "install":
            res = pm.install(args.atlas_id, source=args.source, version=args.version, source_kg=args.source_kg, local_full=args.local_full)
            if args.as_json:
                print(json.dumps(res, indent=2))
            else:
                print(f"Installed {res['atlas_id']}@{res['version']} ({res['total_bytes']:,} bytes in {res['elapsed_ms']} ms, redistributable={res['redistributable']}) -> {res['path']}")
                if args.local_full:
                    print("WARNING: --local-full keeps every local record and is marked redistributable=False (private local research only; do not redistribute).", file=sys.stderr)
            return 0
        if args.cmd == "update":
            res = pm.update(args.atlas_id, source=args.source, version=args.version)
            print(json.dumps(res, indent=2) if args.as_json else f"Updated {res['atlas_id']} to {res['version']} (previous: {res['previous_version']})")
            return 0
        if args.cmd == "rollback":
            res = pm.rollback(args.atlas_id)
            print(json.dumps(res, indent=2) if args.as_json else f"Rolled back {res['atlas_id']} from {res['reverted_from']} to {res['active_version']}")
            return 0
        if args.cmd == "remove":
            res = pm.remove(args.atlas_id)
            print(json.dumps(res, indent=2) if args.as_json else f"Removed {res['atlas_id']}: {res['removed']}")
            return 0
        if args.cmd == "doctor":
            rep = pm.doctor()
            if args.as_json:
                print(json.dumps(rep, indent=2))
            else:
                print(f"ccrcc-atlas doctor: {'OK' if rep['ok'] else 'ISSUES FOUND'} | home={rep['atlas_home']}")
                for p in rep["packages"]:
                    print(f"  - {p['atlas_id']}@{p['version']}: integrity={p['integrity']}")
                if not rep["packages"]:
                    print("  (no package installed: run `ccrcc-atlas install`)")
            return 0 if rep["ok"] else 1
        if args.cmd == "explore":
            with pm.open_store(args.atlas, args.version) as st:
                if args.ev_id:
                    rec = st.explore_id(args.ev_id)
                    if not rec:
                        print(f"Evidence id not found in {st.manifest.atlas_id}@{st.manifest.version}: {args.ev_id}", file=sys.stderr)
                        return 1
                    print(rec.model_dump_json(indent=2) if args.as_json else f"[{rec.evidence_id}] ({rec.atlas_id}@{rec.atlas_version}) {rec.excerpt}")
                    return 0
                if args.cohorts:
                    recs = st.list_cohorts()[:args.limit]
                elif args.gene:
                    recs = st.explore_gene(args.gene, limit=args.limit)
                elif args.query:
                    recs = st.retrieve(args.query, limit=args.limit)
                else:
                    summary = {"atlas": st.ref.model_dump(), "stats": st.stats(), "manifest": st.manifest.model_dump()}
                    print(json.dumps(summary, indent=2) if args.as_json else f"{st.manifest.atlas_id}@{st.manifest.version}: {summary['stats']}")
                    return 0
                if args.as_json:
                    print(json.dumps([r.model_dump() for r in recs], indent=2))
                else:
                    print(f"{st.manifest.atlas_id}@{st.manifest.version} ({len(recs)} records, offline):")
                    for r in recs:
                        print(f"  - [{r.evidence_id}] {r.excerpt}")
            return 0
        if args.cmd == "mcp":
            if args.mcp_cmd == "config":
                print(render_mcp_config(client=args.client, home=args.home, server_name=args.server_name), end="")
                return 0
            run_stdio_server(home=args.home)
            return 0
    except (PackageError, ValueError, PermissionError, FileNotFoundError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
