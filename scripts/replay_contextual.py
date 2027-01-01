"""Read the original published runs. Write only to an external output directory."""
import csv
import hashlib
import importlib
import json
from pathlib import Path
import sys

root = Path.cwd()
out = Path(sys.argv[1]).resolve()
if out.is_relative_to(root):
    raise ValueError('Choose an output directory outside this checkout')
out.mkdir(parents=True, exist_ok=True)
pkg = sys.argv[2]
if pkg not in ('ucatlas', 'ccrcc'):
    raise ValueError('Expected ucatlas or ccrcc')
a = 'uc' if pkg == 'ucatlas' else 'ccrcc'
s = importlib.import_module(pkg+'.sabotage')
prov = importlib.import_module(pkg+'.provenance')
r = root/'runs'/('2026-12-26_v2decision1'+('c' if a=='uc' else ''))
graph = root/'data/graph/kg.sqlite'
def sha(f):
    with f.open('rb') as h:
        return hashlib.file_digest(h, 'sha256').hexdigest()
files = [graph, r/'findings.json', r/'basis.json', root/'evals/qa.yaml', root/'evals/verifier_sabotage.json']
before = [sha(f) for f in files]
v = s.Verifier(store=prov.run_store(r), conv_path=r/'convergence.json', basis=prov.load_basis(r))
st = list(s._statements(json.loads((r/'findings.json').read_bytes())))
def classify(x, contextual):
    v.contextual = contextual
    ok, log = v.check_statement(x)
    if not ok or len(ok['evidence_ids']) != len(x.get('evidence_ids',[])):
        return 'reject', log.get('direction_contradiction') or 'other failure'
    if log.get('direction_review'):
        return 'review', log['direction_review']
    return 'pass',''
rows=[]
for loc,x in st:
    m=s.corrupt_direction(x)
    if not m:
        continue
    text=x[s._text_key(x)]
    word=s.WORD.search(text)
    rows.append([loc, text[max(0,word.start()-25):word.end()+25], *classify(x,False), *classify(m,False), *classify(x,True), *classify(m,True)])
with (out/(a+'_direcciones.csv')).open('x', encoding='utf-8-sig', newline='') as f:
    wr=csv.writer(f)
    wr.writerow(['location','excerpt','clean_before','reason','changed_before','reason_before','clean_now','reason_clean','changed_now','reason_changed'])
    wr.writerows(rows)
from collections import Counter
counts = {k:dict(Counter(row[i] for row in rows)) for k,i in [('original',2),('before',4),('clean',6),('after',8)]}
assert len(rows)==(34 if a=='uc' else 94)
assert counts['before']['reject']==(29 if a=='uc' else 7)
assert not counts['clean'].get('reject')
assert not any(row[4]=='reject' and row[8]!='reject' for row in rows)
assert all(row[8]!='pass' or 'follow-up' in row[1] for row in rows)
assert before == [sha(f) for f in files]
print(a,counts,flush=True)
(out/(a+'_summary.json')).write_text(json.dumps(dict(counts=counts,sha256=dict(zip([str(p.relative_to(root)) for p in files],before))),indent=2))
