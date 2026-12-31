from launch import *
from intervals import *
def test_x1():
 assert hits('["a","B","a","ambiguous",0]',{'A':'A','B':'A'},{'A','C'})==1
 assert hits(json.dumps(['?']*20+['C']),{'C':'C'},{'C'})==0
 assert decode('["C"')==[]
def test_x5():
 k={str(i):str(i+1) for i in range(20)}
 assert decode(json.dumps(list(k)),k)==list(k.values())
 for v in [list(k)[1:],list(k)+['0'],['0']*20,list(k)[1:]+['?'],list(range(20))]:
  assert not decode(json.dumps(v),k)
def test_schedule():
 s=rows(here/'SCHEDULE.csv')
 assert len(s)==600 and len({r['index'] for r in s})==600
 groups=collections.defaultdict(list)
 for r in s:groups[r['experiment'],r['atlas'],r['family'],r['panel'],r['rep']].append(r['arm'])
 assert len(groups)==210
 for k,v in groups.items():assert sorted(v)==(['single','team'] if k[0]=='X1' else list('ABCD'))
def test_intervals():
 assert np.allclose(ci1(np.ones((2,3,20,2))),0)
 c={k:[dict.fromkeys('ABCD',set(range(20)))]*5 for k in range(18)}
 assert np.allclose(ci5(c)[1],0)
 c[0]=[None]*5
 b,i=ci5(c);assert i is None and np.allclose(b,[-1/18,1/18])
