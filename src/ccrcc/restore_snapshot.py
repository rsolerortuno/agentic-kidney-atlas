"""Recover missing LOCAL inputs with exact hashes. Never refresh the archive or replace a file."""
import json
from pathlib import Path
from . import reproducibility as rep
from .paths import ROOT, DATA


def copy_exact(source, destination, expected):
    if destination.exists():
        if rep.sha256(destination) != expected:
            raise ValueError(f"Existing input has different bytes: {destination.name}")
        return False
    if not source.is_file() or rep.sha256(source) != expected:
        raise ValueError(f"No matching archived input: {source.name}")
    destination.parent.mkdir(exist_ok=True, parents=True)
    with source.open("rb") as src, destination.open("xb") as dst:
        while chunk := src.read(1048576):
            dst.write(chunk)
    if rep.sha256(destination) != expected:
        raise ValueError("Copy verification failed")
    return True


def restore(source_data, destination_data, inventory):
    n = 0
    for name, sha in inventory.items():
        src = (source_data / name).resolve()
        dst = (destination_data / name).resolve()
        if not (src.is_relative_to(source_data.resolve()) and dst.is_relative_to(destination_data.resolve())):
            raise ValueError("Invalid input path")
        n += int(copy_exact(src, dst, sha))
    return n


def corpus_inventory():
    if __package__ != "ucatlas":
        return {}
    log = json.loads((DATA / "literature/query_log.json").read_bytes())
    ids = set(log["disease_pmids"])
    for k in ("gene_pmids", "extra_gene_pmids"):
        for values in log.get(k, {}).values():
            ids.update(values)
    pins = json.loads((ROOT / "reproducibility/uc_pubtator_replay.json").read_bytes())
    if set(pins) != {f"{i}.json" for i in ids}:
        raise ValueError("Corpus differs from query log")
    return {"literature/pubtator/" + name: sha for name, sha in pins.items()}


def recover(source):
    inventory = {r["path"]: r["sha256"] for r in rep.load_manifest(rep.MANIFEST)["files"]}
    extra = corpus_inventory()
    inventory.update(extra)
    if extra:
        current = {f.name for f in (DATA/"literature/pubtator").glob("[0-9]*.json")}
        if current.difference(Path(p).name for p in extra):
            raise ValueError("Unregistered publication in the corpus")
    count = restore(source, DATA, inventory)
    rep.require_verified()
    return count


if __name__ == "__main__":
    import sys
    print(recover(Path(sys.argv[1])))
