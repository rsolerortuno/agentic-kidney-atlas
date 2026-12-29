from ccrcc.mcp_servers import kg


def test_missing_explicit_run_never_returns_another_run(tmp_path, monkeypatch):
    folder = tmp_path / "2026-01-01"
    folder.mkdir()
    (folder / "convergence.json").write_text('{"ranking":[1]}')
    missing = tmp_path / "absent"
    monkeypatch.setattr(kg, "RUNS", tmp_path)
    monkeypatch.setenv("CCRCC_RUN_DIR", str(missing))
    assert kg._latest_convergence() is None
    assert not missing.exists()
