"""The mutation probe (scripts/mutation_probe.py): it notices a wrong operator, reports the change that a weak test misses, and puts the file back byte for byte."""
import importlib.util
import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "mutation_probe.py"


def _load():
    spec = importlib.util.spec_from_file_location("mutation_probe", SCRIPT)
    mod = importlib.util.module_from_spec(spec)
    sys.modules["mutation_probe"] = mod
    spec.loader.exec_module(mod)
    return mod


def test_the_probe_catches_what_a_test_checks_misses_what_it_does_not_and_restores_the_file(tmp_path, monkeypatch):
    mp = _load()
    (tmp_path / "toy.py").write_text("def pick(a, b):\n    return a + b if a > b else a - b\n", encoding="utf-8")
    (tmp_path / "test_toy.py").write_text("import sys\nsys.path.insert(0, '.')\nfrom toy import pick\n\n\ndef test_pick():\n    assert pick(3, 1) == 4 and pick(1, 3) == -2\n", encoding="utf-8")
    subprocess.run(["git", "init", "-q"], cwd=tmp_path, check=True)
    subprocess.run(["git", "-c", "user.name=t", "-c", "user.email=t@t", "add", "."], cwd=tmp_path, check=True)
    subprocess.run(["git", "-c", "user.name=t", "-c", "user.email=t@t", "commit", "-q", "-m", "toy"], cwd=tmp_path, check=True)
    monkeypatch.chdir(tmp_path)
    before = (tmp_path / "toy.py").read_bytes()
    caught, survivors = mp.probe(Path("toy.py"), ["pick"], ["test_toy.py"], max_mutants=20, seed=1, timeout=60)
    assert (tmp_path / "toy.py").read_bytes() == before                           # restored byte for byte
    assert caught == 2 and [kind for _, _, kind, _ in survivors] == ["cmp"]        # the two arithmetic changes are caught; a > b becomes a >= b and no test notices because it never has a == b


def test_the_probe_refuses_to_start_when_the_tests_do_not_exist_or_fail(tmp_path, monkeypatch):
    import pytest

    mp = _load()
    (tmp_path / "toy.py").write_text("def pick(a, b):\n    return a + b\n", encoding="utf-8")
    subprocess.run(["git", "init", "-q"], cwd=tmp_path, check=True)
    subprocess.run(["git", "-c", "user.name=t", "-c", "user.email=t@t", "add", "."], cwd=tmp_path, check=True)
    subprocess.run(["git", "-c", "user.name=t", "-c", "user.email=t@t", "commit", "-q", "-m", "toy"], cwd=tmp_path, check=True)
    monkeypatch.chdir(tmp_path)
    with pytest.raises(SystemExit, match="do not pass"):
        mp.probe(Path("toy.py"), ["pick"], ["no_such_test_file.py"], max_mutants=5, timeout=60)
    assert (tmp_path / "toy.py").read_text(encoding="utf-8") == "def pick(a, b):\n    return a + b\n"


def test_the_commands_of_the_reproduction_guide_name_files_that_exist():
    root = Path(__file__).resolve().parents[1]
    guide = (root / "docs" / "reproduction.md").read_text(encoding="utf-8")
    commands = [line for line in guide.splitlines() if "uv run python scripts/mutation_probe.py" in line]
    assert commands
    for line in commands:
        module, _functions, tests = line.split("scripts/mutation_probe.py", 1)[1].split()[:3]
        assert (root / module).is_file(), module
        for name in tests.split(","):
            assert (root / name).is_file(), name
