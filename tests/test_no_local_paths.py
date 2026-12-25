"""B15: no tracked text file carries the path of a person's home folder (a review found the new run folders with it; the earlier blocks scrubbed the old ones to USER)."""
import re
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
HOME = re.compile(rb"(?:[A-Za-z]:(?:\\\\|\\|/)+Users(?:\\\\|\\|/)+|(?<![A-Za-z0-9.])/c/Users/|(?<![A-Za-z0-9.])/Users/|(?<![A-Za-z0-9.])/home/)([A-Za-z0-9_.-]+)")   # a URL such as https://x.org/home/about is not a path
ALLOWED = {b"USER", b"user", b"you", b"name", b"runner", b"<name>", b"claude"}          # claude: the account of the cloud sandbox of the M13 ccRCC runs, not a person
FROZEN = ("docs/block-12/",)                       # hash-pinned Block 12 artifacts keep what they recorded


def test_no_tracked_file_names_a_home_folder():
    files = subprocess.run(["git", "ls-files", "-z"], cwd=ROOT, capture_output=True, check=True).stdout.split(b"\0")
    bad = []
    for name in (f.decode("utf-8") for f in files if f):
        if name.startswith(FROZEN) or name.endswith((".png", ".gz", ".parquet", ".pdf", ".zip", ".ico", ".woff", ".woff2")):
            continue
        p = ROOT / name
        if not p.is_file():
            continue
        data = p.read_bytes()
        if b"\0" in data[:4096]:
            continue
        for m in HOME.finditer(data):
            if m.group(1) not in ALLOWED:
                bad.append((name, m.group(0)[:60].decode("utf-8", "replace")))
                break
    assert not bad, f"home folder in tracked files: {bad[:10]}"
