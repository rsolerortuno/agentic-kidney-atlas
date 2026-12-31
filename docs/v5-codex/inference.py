"""Candidate analysis kernels. Inputs must be validated and decoded by the independent scorer."""
from itertools import combinations
import numpy as np
B=99999
H=['X1','X5','GPT-Claude','GPT-Gemini','GPT-rules','Claude-Gemini','Claude-rules','Gemini-rules']
def holm(p):
 if set(p)!=set(H):raise ValueError('eight prespecified IDs required')
 v=[1. if p[h] is None else float(p[h]) for h in H]
 if not all(0<=x<=1 for x in v):raise ValueError('invalid p')
 result={};mx=0
 for j,i in enumerate(sorted(range(8),key=v.__getitem__)):
  mx=max(mx,min(1.,(8-j)*v[i]))
  result[H[i]]=None if p[H[i]] is None else mx
 return result
def sign_test(values,seed,pairs=None):
 values=np.asarray(values,dtype=float)
 if not np.isfinite(values).all():raise ValueError('missing data')
 obs=values.sum();rng=np.random.default_rng(seed);hits=0
 size=len(values) if pairs is None else int(np.max(pairs))+1
 for b in range(0,B,512):
  signs=rng.integers(0,2,(min(512,B-b),size),dtype=np.int8)*2-1
  if pairs is not None:signs=signs[:,pairs[:,0]]*signs[:,pairs[:,1]]
  hits+=int(np.sum(abs(np.sum(signs*values,axis=1))>=abs(obs)-1e-12))
 return obs,(hits+1)/(B+1)
def x1(x):
 # atlas x provider x pair x [team,single]. Failed assignments already scored by delivery.
 x=np.asarray(x,float)
 if x.shape!=(2,3,20,2) or not np.all((x>=0)&(x<=20)&(x==np.floor(x))):raise ValueError('incomplete X1')
 return sign_test((x[...,0]-x[...,1]).ravel()/120,51001)
def j(a,b):return len(a&b)/len(a|b)
def x5(cells):
 # Each cell is an ordered list of five session blocks. None means a missing or invalid block.
 if set(cells)!={(d,f,p) for d in range(2) for f in range(3) for p in range(3)}:raise ValueError('missing cells')
 vals=[];pairs=[];offset=0
 for key in sorted(cells):
  if len(cells[key])!=5:raise ValueError('keep all slots')
  q=[v for v in cells[key] if v is not None];n=len(q)
  if n<2:return None,None
  if any(set(v)!=set('ABCD') or any(not isinstance(z,set) or len(z)!=20 for z in v.values()) for v in q):raise ValueError('invalid top K')
  for i,k in combinations(range(n),2):
   a,b=q[i],q[k]
   term=sum(j(a[u],b[u])+j(a[v],b[v])-j(a[u],b[v])-j(a[v],b[u]) for u,v in ['AB','DC'])/4
   vals.append(term/(18*n*(n-1)/2));pairs.append((offset+i,offset+k))
  offset+=n
 return sign_test(vals,51002,np.asarray(pairs))
def benchmark(case_rows):
 # Each row: atlas, class (control/error), connected group, correct binary flags for GPT,Claude,Gemini,rules.
 rows=list(case_rows)
 if len(rows)!=1200:raise ValueError('test size')
 groups=sorted(set(r[2] for r in rows))
 if not all(groups):raise ValueError('blank group')
 x=np.zeros((len(groups),4))
 for d in ('uc','ccrcc'):
  for cls,n in [('control',150),('error',450)]:
   subset=[r for r in rows if r[:2]==(d,cls)]
   if len(subset)!=n:raise ValueError('class totals')
   for r in subset:
    if len(r)!=7 or not set(r[3:])<={0,1}:raise ValueError('unknown verdict')
    x[groups.index(r[2])]+=np.array(r[3:])/(4*n)
 return {H[h]:sign_test(x[:,a]-x[:,b],51001+h) for h,(a,b) in enumerate(combinations(range(4),2),2)}
