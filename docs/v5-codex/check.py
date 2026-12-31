from transport import *
import csv,collections
def read(p):return json.loads(p.read_bytes())
def rows(p):
 with p.open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def scoremap(root):
 canon=set();aliases=collections.defaultdict(set)
 with (root/'data/raw/hgnc_complete_set.txt').open(encoding='utf8') as f:
  for row in csv.DictReader(f,delimiter='\t'):
   if row['status']!='Approved':continue
   g=row['symbol'];canon.add(g)
   for field in ('alias_symbol','prev_symbol'):
    for k in row[field].split('|'):
     if k:aliases[k].add(g)
 return {k:next(iter(v)) for k,v in aliases.items() if len(v)==1}|{g:g for g in canon}
def gold(root,a):
 mod='ucatlas.evaluate' if a=='uc' else 'ccrcc.outcomes'
 cmd='from '+mod+' import clinical_targets;import json;print(json.dumps(sorted(set(clinical_targets()["gene"]))))'
 g=json.loads(sp.check_output([root/'.venv/Scripts/python.exe','-B','-c',cmd],cwd=root))
 m=read(here/'SNAPSHOTS.json')[a]
 assert len(g)==m['clinical_n'] and hashlib.sha256(('\n'.join(g)+'\n').encode()).hexdigest()==m['clinical_gene_set_sha256']
 return set(g)
def decode(text,keys=None):
 try:x=json.loads(text)
 except ValueError:return []
 if type(x)!=list:return []
 if keys is not None:
  if len(x)!=20 or any(type(i)!=str or i not in keys for i in x) or len(set(x))!=20:return []
  return [keys[i] for i in x]
 return [v.strip().upper() if type(v)==str else '' for v in x[:20]]
def hits(text,lookup,refs):
 return len({lookup.get(g) for g in decode(text)}&refs)
def audit(w):
 p=w/'design_private/packets';extras={}
 for r in rows(here/'INPUTS.csv'):
  f=w/r['atlas']/r['path']
  assert sha(f)==r['sha256'],f
 for a in ('uc','ccrcc'):
  root=w/a
  for f in ('data/literature/chunks.parquet','runs/2026-12-30_v5fixed/convergence.json'):
   extras[a+'/'+f]=sha(root/f)
  ref=gold(root,a);labels=scoremap(root)
  print(a,len(ref),len(labels),'unmapped',len(ref-set(labels)))
  assert len(labels)>40000
  seen=set()
  for j in range(1,4):
   maps=set()
   for rep in range(1,6):
    stem=f'{a}_{j}_{rep}_'
    def get(k):
     f=p/(stem+k+'.json');extras['design_private/packets/'+f.name]=sha(f)
     return read(f)
    key=get('key');names=key['genes'];drug=key['drugs'];base=get('A')
    assert len(base)==len(names)==len(set(names.values()))==len(set(r[0] for r in base))==100
    assert sum(bool(r[-1]) for r in base)==20
    maps.add(tuple(sorted(names.items())))
    if rep==1:
     genes=set(names.values());assert not genes&seen;seen.update(genes)
    assert genes==set(names.values())
    for arm in 'ABCD':
     view=get(arm)
     assert len(view)==100
     for r,t in zip(view,base):
      assert t[1]==names[t[0]] and t[0]==r[0] and r[1]==(t[1] if arm in 'AD' else t[0])
      assert r[2:-1]==t[2:-1] and [drug[x] if arm in 'CD' else x for x in r[-1]]==t[-1]
    decoded={r[1]:[r[2:-1],sorted(r[-1])] for r in base}
    if rep==1:original=decoded
    assert original==decoded
   assert len(maps)==5
 target=here/'LOCK.json'
 if target.exists():assert extras==read(target)
 else:save(target,extras)
 print('verified',len(extras))
if __name__=='__main__':audit(Path(sys.argv[1]))
