import numpy as np
from itertools import combinations
from statistics import NormalDist
from inference import j,B
def ci1(x):
 x=np.asarray(x,float)
 if x.shape!=(2,3,20,2) or not np.isfinite(x).all():raise ValueError
 d=(x[...,0]-x[...,1]).reshape(6,20)
 rng=np.random.default_rng(52001)
 boot=sum(rng.choice(row,(B,20)).mean(1) for row in d)/6
 return np.quantile(boot,[.025,.975,.003125,.996875])
def avg(q):
 return np.mean([sum(j(a[u],b[u])+j(a[v],b[v])-j(a[u],b[v])-j(a[v],b[u]) for u,v in ['AB','DC'])/4 for a,b in combinations(q,2)])
def ci5(cells):
 if len(cells)!=18 or any(len(c)!=5 for c in cells.values()):raise ValueError
 var=mean=0.;bounds=np.zeros(2);possible=True
 for c in cells.values():
  q=[v for v in c if v is not None];n=len(q);p=n*(n-1)/20
  m=avg(q) if n>=2 else 0
  bounds+=(m*p+np.array([-1,1])*(1-p))/18
  mean+=m/18
  if n<3:possible=False;continue
  leave=[avg(q[:i]+q[i+1:]) for i in range(n)]
  var+=(n-1)*np.var(leave)/18**2
 return bounds,([mean+NormalDist().inv_cdf(p)*var**.5 for p in [.025,.975,.003125,.996875]] if possible else None)
