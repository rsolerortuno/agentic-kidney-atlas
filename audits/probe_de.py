import sqlite3,pathlib,runpy,json,collections,hashlib
import sys
p=pathlib.Path(sys.argv[1]).resolve()
db=sqlite3.connect(p.as_uri()+'?mode=ro',uri=True)
digest = hashlib.sha256(p.read_bytes()).hexdigest()
print(digest)
direction=runpy.run_path("src/ccrcc/semantic.py")["_direction"]
c=collections.Counter()
adapt=runpy.run_path("src/ccrcc/integrity.py")["adapt_legacy"]
for eid,source,row in db.execute("select id,source,props from evidence where type='omics_de'"):
 e=json.loads(row);e['type']='omics_de'
 x=adapt(dict(e,evidence_id=eid,source=source),gene=e["gene"],layer=e["layer"],contrast="tumor_vs_normal",provenance=dict(commit=sys.argv[2],dataset_version="historical",input_hash=digest,method=e["method"],source=source,source_contrast="tumor_vs_normal"))
 c[e.get("unit")]+=1
 if not e.get('significant') or not e.get('log2fc'):continue
 c['tested']+=1
 for word in ('upregulation','downregulation'):
  t=f"{e['gene']} {e['layer']} {word}."
  expected=(word=='upregulation')!=(e['log2fc']>0)
  flagged=bool(direction(t,e['gene'],[e]))
  c['TP' if expected and flagged else 'TN' if not expected and not flagged else 'FP' if flagged else 'FN']+=1
print(c)