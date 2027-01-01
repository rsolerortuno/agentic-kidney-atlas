"""Verify every record of an isolated migration via the public graph reader."""
from .graph import GraphStore
import sys
import json


def audit(path):
    store = GraphStore(path)
    db = store.conn
    db.execute("PRAGMA query_only=ON")
    counts = {}
    try:
        for table in ("nodes", "evidence"):
            n = 0
            ids = db.execute(f"SELECT id FROM {table}")
            while batch := ids.fetchmany(300):
                keys = [r[0] for r in batch]
                rows = (store.get_evidence(keys) if table == "evidence" else
                        [store.get_node(k) for k in keys])
                if len(rows) != len(keys) or json.loads(json.dumps(rows, allow_nan=False)) != rows:
                    raise ValueError(f"{table} round trip failed at {n}")
                n += len(rows)
            counts[table] = n
        context = {r[0] for r in db.execute("SELECT evidence_id FROM context_only")}
        found = {r["evidence_id"] for gene, in db.execute("SELECT DISTINCT gene_id FROM context_only")
                 for r in store.context_for(gene)}
        if found != context:
            raise ValueError("Unresolved context")
        counts["context"] = len(found)
        return counts
    finally:
        db.close()


if __name__ == "__main__":
    print(json.dumps(audit(sys.argv[1])))
