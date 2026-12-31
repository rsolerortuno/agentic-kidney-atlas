"""Custodian only. Use immutable molecular tables and the disjoint panel assignments."""
import hashlib,sys,sqlite3,csv,json,math,random,collections,secrets
from pathlib import Path
import pyarrow.parquet as pq
w=Path(sys.argv[1]);priv=w/'design_private'; packets=priv/'packets';packets.mkdir(exist_ok=True)
def write(path,data):
 b=json.dumps(data,ensure_ascii=False,allow_nan=False,separators=(',',':')).encode()
 if path.exists():assert b==path.read_bytes(),path
 else:path.write_bytes(b)
 return hashlib.sha256(b).hexdigest(),len(b)
seed=priv/'seed.txt'
if not seed.exists():seed.write_text(secrets.token_hex(32))
panels=list(csv.DictReader((priv/'candidate_assignments.csv').open()))
summary=[]
for a in ('uc','ccrcc'):
 base=w/'frozen_inputs'/a/'data'
 def unique(name,cols,layer=None):
  table=pq.read_table(base/'processed'/(name+'.parquet'),columns=['gene']+cols+(['layer'] if layer else [])).to_pylist()
  group=collections.defaultdict(list)
  for r in table:
   if not layer or r['layer']==layer:
    group[r['gene']].append([float('%.6g'%r[c]) if r[c]!=None and math.isfinite(r[c]) else None for c in cols])
  return {g:s[0] for g,s in group.items() if len(s)==1}
 uc=a=='uc'
 rna=unique('meta',['meta_log2fc','meta_padj','k']) if uc else unique('de_results',['log2fc','padj','n_pairs'],'rna')
 prot=unique('proteomics',['log2_ratio','padj']) if uc else unique('de_results',['log2fc','padj'],'protein')
 adj=unique('composition_effect',['adjusted_log2fc','adjusted_padj']) if uc else {}
 links=collections.defaultdict(set)
 db=sqlite3.connect((base/'graph/kg.sqlite').as_uri()+'?mode=ro&immutable=1',uri=True)
 for g,v in db.execute("select y.name,x.name from claims l join nodes x on x.id=l.subject join nodes y on y.id=l.object join evidence e on e.id=l.evidence_id where e.type='open_targets_drug' and l.predicate='targets' and y.type='Gene' and x.type='Drug'"):
  if g and v:links[g].add(v)
 db.close()
 for j in ('1','2','3'):
  genes=[r['gene'] for r in panels if r['atlas']==a and r['panel']==j]
  assert len(genes)==len(set(genes))==100 and sum(bool(links[g]) for g in genes)==20
  drugs=sorted(set.union(*(links[g] for g in genes)))
  source={g:rna[g]+prot.get(g,[None,None])+(adj.get(g,[None,None]) if uc else []) for g in genes}
  assert all(q[0]!=None for q in source.values())
  for rep in range(1,6):
   key=f'{a}_{j}_{rep}'
   rng=random.Random(seed.read_text()+key)
   order=rng.sample(genes,len(genes))
   ids=dict(zip(genes,['Q%05d'%x for x in rng.sample(range(10000,99999),100)]))
   code=dict(zip(drugs,['D%05d'%x for x in rng.sample(range(10000,99999),len(drugs))]))
   names={v:k for k,v in ids.items()};rev={v:k for k,v in code.items()}
   inventory={g:rng.sample(sorted(links[g]),len(links[g])) for g in genes}
   write(packets/(key+'_key.json'),dict(genes=names,drugs=rev))
   for arm in 'ABCD':
    rows=[[ids[g],g if arm in 'AD' else ids[g],*source[g],[m if arm in 'AB' else code[m] for m in inventory[g]]] for g in order]
    for g,r in zip(order,rows):
     assert names[r[0]]==g and r[1]==(g if arm in 'AD' else r[0])
     assert r[2:-1]==source[g] and [m if arm in 'AB' else rev[m] for m in r[-1]]==inventory[g]
    name=key+'_'+arm+'.json';h,n=write(packets/name,rows)
    summary.append(dict(file=name,sha256=h,bytes=n,genes=100,cues=20,proteins=sum(r[5]!=None for r in rows)))
with (priv/'index.csv').open('w',newline='') as f:
 s=csv.DictWriter(f,fieldnames=summary[0]);s.writeheader();s.writerows(summary)
print('validated',len(summary),max(q['bytes'] for q in summary))
