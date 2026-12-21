"""Cross-check source and target regret with independent SciPy HiGHS epigraphs on normalized weights."""
from pathlib import Path
from fractions import Fraction
import csv,numpy as np,scipy,sys,hashlib,json
from scipy.optimize import linprog
from itertools import combinations
from collections import defaultdict
from statistics import mean
def scan(file):
 with open(file,encoding='utf-8-sig')as f:return list(csv.DictReader(f))
def val(x):return float(Fraction(x))
d1,d2=map(Path,sys.argv[1:3])
fs=['scores','menus','choices','outcomes','adverse','uses','contrast']
for f in fs:
 assert (d1/(f+'.csv')).read_bytes()==(d2/(f+'.csv')).read_bytes()
def read(name):return scan(d1/(name+'.csv'))
scores=defaultdict(dict)
rows=read('scores')
for t in rows:
 if t['method']not in scores[t['panel']]:scores[t['panel']][t['method']]=[]
 v=scores[t['panel']][t['method']];assert len(v)==int(t['axis'])-1
 v.append(val(t['exact']))
maps={u:{m:np.array(row)for m,row in v.items()} for u,v in scores.items()}
readjson=lambda s:json.loads(Path('input/op/'+s+'.json').read_bytes())
config={z['name']:z['datasets']for z in readjson('op_config')['presets']if 'datasets'in z}
dat={};methods={r['name']for r in readjson('method_info') if r['type']=='method'}
for r in readjson('op_results'):
 if r['method_name']in methods and r['succeeded']:
  k=r['method_name']+('|'+r['paramset_name']if r['paramset_name']else '')
  dat.setdefault(k,{})[r['dataset_name']]=dict(zip(r['metric_names'],r['metric_values']))['mean_pearson_per_cell']
for t in rows:
 if t['panel']in ['2021','2022']:
  assert {k for k,v in dat.items()if len(v)==8}==set(maps[t['panel']])
  g=['gex2adt','adt2gex','gex2atac','atac2gex'][int(t['axis'])-1]
  id=next(w for w in config[g]if t['panel']in w);z=dat[t['method']][id]
 else:
  dep=[30,60,90,120,150,180,300,420,540][int(t['axis'])-1]
  z=float(next(v['loop_f1_stored']for v in scan('input/hic.csv') if v['method']==t['method']and v['panel']==t['panel']and int(v['depth_m'])==dep))
 assert abs(z-float(t['value']))<1e-12
diff=[];count=0
def near(z,q):
 diff.append(abs(z-q));assert diff[-1]<1e-8,(z,q)
def lp(f,g):
 global count
 count+=1
 p=linprog(-np.array(f),A_ub=g,b_ub=[0]*len(g),A_eq=[[1]*(len(f)-1)+[0]],b_eq=[1],bounds=[(0,None)]*(len(f)-1)+[(None,None)],method='highs')
 return -p.fun if p.success else -np.inf
def oracle(x,S):
 n=len(next(iter(x.values())))
 return max([0]+[lp([0]*n+[1],[list(x[b]-x[q])+[1]for b in S])for q in x if q not in S])
def picked(x,y,S):
 n=len(next(iter(x.values())));out=0
 order=sorted(S,key=lambda m:(-sum(x[m]),m))
 if len(S)==1:return max(max(z-y[S[0]])for z in y.values())
 for j,m in enumerate(order):
  rivals=order[:j]+order[j+1:]
  A=[list(x[q]-x[m])for q in rivals]
  if j and lp([0]*n+[1],[a+[int(q in order[:j])]for q,a in zip(rivals,A)])<=1e-11:continue
  for z in y.values():out=max(out,lp(list(z-y[m])+[0],[a+[0]for a in A]))
 return out
g=defaultdict(list)
for t in read('menus'):
 x=maps[t['source']];S=t['menu'].split(';')
 val1=oracle(x,S);near(val1,val(t['minimax']))
 b=np.max(list(x.values()),axis=0)-np.max([x[q]for q in S],axis=0)
 near(b.max(),val(t['max_endpoint']));near(b.sum(),val(t['sum_endpoints']))
 g[t['source'],int(t['k'])].append((tuple(S),round(val1,10),round(b.max(),10),round(b.sum(),10),-round(sum(sum(x[m])for m in S),10)))
for r in read('choices'):
 x=maps[r['source']];k=int(r['k']);S=tuple(r['menu'].split(';'));v=g[r['source'],k]
 assert set(z[0]for z in v)==set(combinations(sorted(x),k))
 if r['rule']=='average':assert S==tuple(sorted(sorted(x,key=lambda m:(-sum(x[m]),m))[:k]))
 else:
  idx=(1,4,0)if r['rule']=='robust'else (2,3,4,0)
  assert S==min(v,key=lambda row:tuple(row[i]for i in idx))[0]
for r in read('outcomes'):
 x=maps[r['source']];y=maps[r['target']];S=r['menu'].split(';')
 near(oracle(y,S),float(r['perfect_in_menu']));near(picked(x,y,S),float(r['worst']))
 near(float(r['absent'])+float(r['selection']),float(r['worst']))
 n=len(next(iter(x.values())))
 def use(w):
  m=min(S,key=lambda q:(-round(x[q]@w,12),-round(sum(x[q]),12),q))
  return max(z@w for z in y.values())-y[m]@w
 near(use(np.ones(n)/n),float(r['equal']));near(mean(use(w)for w in np.eye(n)),float(r['pure_average']))
# Probe decision integrity by varying all target outcomes. The decision API has no target parameter.
import replay as r
tabs,_=r.panels()
from unittest.mock import patch
probes=0;calls=[]
def signature(dst):
 return [{k:v for k,v in t.items()if k in ('source','target','k','rule','menu','axis','chosen')}for t in scan(dst/'uses.csv')]
orig=signature(d1)
for a,b in [('2021','2022'),('2022','2021'),('K562','CH12-LX'),('CH12-LX','K562')]:
 changed={m:tuple(Fraction((i+2*j)%11,12)for j,_ in enumerate(v))for i,(m,v)in enumerate(tabs[b].items())}
 assert changed!=tabs[b]
 x=tabs[a]
 for k in (1,2,3):
  M,ch=r.menus(x,k)
  for t in orig:
   if t['source']!=a or int(t['k'])!=k:continue
   S=ch[t['rule']][0]
   w=r.weights(r.dim(x))[int(t['axis'])]
   m=r.choose(x,S,w);r.loss(changed,m,w)
   assert t['menu']==';'.join(S)and t['chosen']==m
   probes+=1
print(json.dumps(dict(files_matched=len(fs),score_fields=len(rows),menus=len(read('menus')),decisions=len(read('choices')),comparisons=len(diff),max_abs_error=float(max(diff)),lp=count,scipy=scipy.__version__,source_only_replay=probes,main_pairs=4),indent=1))
