"""Block 18 v2 Codex transport for the pre-registered ccRCC arms."""
import json
import os
import re
import subprocess
import time
from pathlib import Path

TIERS = json.loads((Path(__file__).resolve().parents[1]/"docs/model-tiers.json").read_text(encoding="utf-8"))["families"]["codex"]
STRONG, WEAK = TIERS["strong"], TIERS["weak"]
SHA = "1C5A4E92537223ADFCAA998E19F8ED1B3CDD6B69BFD06F911A2B1DDAB257030E"
SERVERS = ("cell-mcp", "external-mcp", "kg-mcp", "omics-mcp", "pathway-mcp")


def agent_spec(name):
    header, body = Path(f".claude/agents/{name}.md").read_text(encoding="utf-8-sig").split("\n---", 1)
    tools = re.search(r"^tools: (.+)$", header, re.M)[1]
    allowed = {}
    for server, tool in re.findall(r"mcp__([\w-]+)__(\w+)", tools):
        if server not in SERVERS:
            raise ValueError(server)
        allowed.setdefault(server, []).append(tool)
    return allowed, "Use only these tools: " + tools + "\n" + body


def command(role, run, weak=False):
    model, effort = (WEAK, "medium") if weak else (STRONG, "low")
    cmd = [os.environ.get("B18_CLI","codex"), "exec", "-p", "b18v2ccrcc", "--ephemeral", "--json",
           "-s", "workspace-write", "-m", model, "-c", f'model_reasoning_effort="{effort}"',
           "-c", "features.multi_agent=false", "-c", "features.apps=false"]
    allowed = agent_spec(role)[0] if role.endswith("-agent") else {}
    for server in SERVERS:
        key = "mcp_servers." + server
        if role == "synthesis" or (role.endswith("-agent") and server not in allowed):
            cmd.extend(["-c", key + ".enabled=false"])
        else:
            cmd.extend(["-c", key + ".env.CCRCC_RUN_DIR=" + json.dumps(run)])
            if server in allowed:
                cmd.extend(["-c", key + ".enabled_tools=" + json.dumps(allowed[server])])
    return cmd + ["-"]


def collect(raw, transcript):
    usage = None
    replies = 0
    with transcript.open("x", encoding="utf-8") as out:
        for line in raw.read_text(encoding="utf-8").splitlines():
            ev = json.loads(line)
            if ev["type"] == "turn.completed":
                usage = ev.get("usage")
            item = ev.get("item", {})
            if ev["type"]=="item.completed" and item.get("type")=="command_execution":
                replies += 1
                blocks = [{"type":"tool_use","id":item["id"],"name":"shell"},
                          {"type":"tool_result","tool_use_id":item["id"],
                           "content":item.get("aggregated_output",""),"is_error":bool(item.get("exit_code"))}]
                print(json.dumps({"message":{"content":blocks}}),file=out)
            if ev["type"] != "item.completed" or item.get("type") != "mcp_tool_call":
                continue
            replies += 1
            result = item.get("result") or {}
            name = f"mcp__{item['server']}__{item['tool']}"
            blocks = [{"type": "tool_use", "id": item["id"], "name": name},
                      {"type": "tool_result", "tool_use_id": item["id"],
                       "content": result.get("content") or str(item.get("error") or ""),
                       "is_error": bool(item.get("error") or result.get("isError"))}]
            print(json.dumps({"message": {"content": blocks}}), file=out)
    return {"tokens": usage, "tool_replies": replies, "turns": None, "cost_usd": None}


def session(role, run, prompt, transcript, env, timeout, weak=False):
    if role.endswith("-agent"):
        prompt = agent_spec(role)[1] + "\n" + prompt
    if role.endswith("-agent") or role=="synthesis":
        prompt = ("Codex tool mapping: Read = shell Get-Content of the specified run input files only. "
                  "Write = apply_patch or PowerShell Set-Content for the requested output JSON only. "
                  "Use relative paths from the repository root. No other shell actions. "
                  "Use these equivalents even if literal Read or Write tools are absent. "
                  "This run has no decision_pool.json. Do not access files outside this run.\n" + prompt)
    raw = transcript.with_suffix(".raw")
    started = time.monotonic()
    with raw.open("xb") as out, transcript.with_suffix(".stderr").open("xb") as err:
        proc = subprocess.Popen(command(role, run, weak), env=env, stdin=subprocess.PIPE, stdout=out, stderr=err)
        try:
            proc.communicate(prompt.encode("utf-8"), timeout=timeout)
        except subprocess.TimeoutExpired:
            subprocess.run(["taskkill", "/T", "/F", "/PID", str(proc.pid)], check=True)
            proc.wait()
    return dict(role=role, model=WEAK if weak else STRONG, effort="medium" if weak else "low",
                exit_code=proc.returncode, minutes=round((time.monotonic()-started)/60, 3),
                **collect(raw, transcript))


def smoke(role):
    from tempfile import mkdtemp
    folder = Path(mkdtemp(dir=".venv", prefix="smoke"))
    print(folder, flush=True)
    rec = session(role, "", "Reply only OK without using any tools.",
                  folder / "test.jsonl", os.environ.copy(), 180, role.endswith("-agent"))
    print(rec)
    return rec["exit_code"]



def run_x1(run):
    from concurrent.futures import ThreadPoolExecutor
    import hashlib
    import shutil
    graph = Path("data/graph/kg.sqlite")
    def digest():
        with graph.open("rb") as stream:
            return hashlib.file_digest(stream, "sha256").hexdigest().upper()
    if not re.fullmatch(r"\d{4}-\d\d-\d\d_v2k20codex(?:(?:hteam[123]|single)(?:retry1)?|hteam4)", run):
        raise ValueError(run)
    if digest() != SHA:
        raise RuntimeError("Graph drift")
    folder = Path("runs") / run
    folder.mkdir()
    tr = folder / "transcripts"
    tr.mkdir()
    backup = tr / "graph.bak"
    shutil.copyfile(graph, backup)
    env = dict(os.environ, CCRCC_RUN_DIR=run, ATLAS_TARGET_RULE="front_page", UV_OFFLINE="1")
    env.pop("ATLAS_BLINDING_MAP", None)
    env.pop("ATLAS_EVAL_TASKS", None)
    env.update(UV_NO_CACHE="1", UV_NO_SYNC="1", UV_PROJECT_ENVIRONMENT=str(Path(".venv/b18/local").resolve()))
    team = "hteam" in run
    role = "orchestrator" if team else "single"
    filename = "report_k20" if team else "report_single_k20"
    prompt = Path(f".claude/commands/{filename}.md").read_text(encoding="utf-8")
    prompt += f"\nRun only {folder.as_posix()}. Do not edit code or other runs. Do not use web or external apps."
    if not team:
        prompt += "\nHere are the six specialist instructions. Apply them yourself to the single output only. Read and Write map to Get-Content and Set-Content or apply_patch inside this run. No decision pool is provided.\n"
        for name in ("omics","literature","external","cell","pathway","applied"):
            prompt += agent_spec(name+"-agent")[1]+"\n"
    if team:
        prompt += f"""
Codex step 2 dispatch protocol: after step 1 create {folder.as_posix()}/dispatch.txt containing START.
The launcher automatically starts all six named specialists in parallel for this run with the specified prompts.
Wait for {folder.as_posix()}/done.txt by polling with a sleep. Do not spawn other agents.
If done.txt contains FAILED, stop. Otherwise continue at step 3. Never inspect transcripts."""
    attempts = []
    record = dict(run=run, strong=STRONG, weak=WEAK, calls=attempts, billing="subscription")
    def specialist(name):
        question = " ".join(prompt.split("Question:")[1].split('"')[1].split())
        output = re.search(re.escape(name) + r'.*?RUN/(agent_\w+.json)', prompt)[1]
        task = f"Question: {question}. Write your output to {folder.absolute().as_posix()}/{output}."
        return session(name, run, task, tr / (name+".jsonl"), env, 2400, True)
    try:
        import sys
        with (tr/"integration.log").open("xb") as log:
            subprocess.run([sys.executable, "scripts/integrate.py"], env=env, stdout=log,
                           stderr=subprocess.STDOUT, check=True, timeout=600)
        prompt += f"""
Step 1 was executed exactly once by the launcher before this session. Its output follows.
{(tr/"integration.log").read_text(encoding="utf-8")}
Start with step 2. Never run integration again. Use uv run python as specified."""
        with ThreadPoolExecutor(max_workers=7) as pool:
            lead = pool.submit(session, role, run, prompt, tr / (role+".jsonl"), env, 10800 if team else 3600)
            if team:
                while not lead.done():
                    if (folder/"dispatch.txt").exists() and (folder/"convergence.json").exists():
                        names = re.findall(r"- .([\w-]+-agent).: ", prompt)
                        if len(names) != 6:
                            raise ValueError(names)
                        attempts.extend(pool.map(specialist, names))
                        ok = all(c["exit_code"] == 0 for c in attempts) and all((folder/n).exists() for n in re.findall(r"RUN/(agent_\w+.json)", prompt))
                        (folder/"done.txt").write_text("OK" if ok else "FAILED")
                        break
                    time.sleep(2)
            attempts.append(lead.result())
    finally:
        if digest() != SHA:
            shutil.copyfile(backup, graph)
        record["graph_unchanged"] = digest() == SHA
        if record["graph_unchanged"]:
            backup.unlink()
        record["missing_specialists"] = [n for n in re.findall(r"RUN/(agent_\w+.json)", prompt) if not (folder/n).exists()] if team else []
        record["complete"] = not record["missing_specialists"] and (folder/"verification_final.json").exists() and len(attempts)==(7 if team else 1) and all(c["exit_code"]==0 for c in attempts)
        (folder/"session.json").write_text(json.dumps(record, indent=2)+"\n", newline="\n")
        print(record)
    return 0 if record["complete"] and record["graph_unchanged"] else 1


if __name__ == "__main__":
    import sys
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("run")
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--strong", default=STRONG)
    parser.add_argument("--weak", default=WEAK)
    args = parser.parse_args()
    if (args.strong,args.weak)!=(STRONG,WEAK):
        parser.error("Amend the registered tiers before changing models")
    if args.dry_run:
        roles = ["single"] if "single" in args.run else ["orchestrator"] + re.findall(
            r"- .([\w-]+-agent).: ",Path(".claude/commands/report_k20.md").read_text(encoding="utf-8"))
        for role in roles:
            print(json.dumps(command(role,args.run,role.endswith("-agent"))))
    else:
        sys.exit(run_x1(args.run))
