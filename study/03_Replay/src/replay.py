"""Exact, conditional on archived values. No outcomes from another panel enter shortlist or choice."""
import csv,sys,hashlib,json
from itertools import combinations
from pathlib import Path
from fractions import Fraction as F
import decision as old
old.BASE=Path('input')
dot=old.dot
def put(p,rows):
 with p.open('x',encoding='utf-8-sig',newline='')as f:
  w=csv.DictWriter(f,fieldnames=rows[0].keys(),lineterminator='\n');w.writeheader();w.writerows(rows)
def read(p):
 with Path(p).open(encoding='utf-8-sig')as f:return list(csv.DictReader(f))
def panels():
 q=old.restrict(old.load(Path('input/op')),range(8))
 assert len(q)==11
 A={m:x[::2]for m,x in q.items()};B={m:x[1::2]for m,x in q.items()}
 pooled={m:tuple((x+y)/2 for x,y in zip(A[m],B[m]))for m in q}
 assert pooled=={r['configuration']:tuple(F(r[k])for k in old.DIR)for r in read('input/v4_means.csv')}
 data=read('input/hic.csv')
 def hic(panel):
  v={(r['method'],int(r['depth_m'])):F(r['loop_f1_stored'])for r in data if r['panel']==panel}
  assert len(v)==81
  return {m:tuple(v[m,d]for d in (30,60,90,120,150,180,300,420,540))for m in sorted({k[0]for k in v})}
 P,Q=hic('K562'),hic('CH12-LX')
 assert len(P)==9 and P.keys()==Q.keys()and 'Baseline' in P
 return {'2021':A,'2022':B,'K562':P,'CH12-LX':Q},pooled
def dim(x):return len(next(iter(x.values())))
def div(a,b):return tuple(i-j for i,j in zip(a,b))
def priority(x,m):return (-sum(x[m]),m)
def choose(x,S,w):return min(S,key=lambda m:(-dot(x[m],w),priority(x,m)))
def weights(n):
 return [(F(1,n),)*n]+[tuple(F(i==j)for j in range(n)) for i in range(n)]
def loss(y,m,w):return max(dot(row,w)for row in y.values())-dot(y[m],w)
def oracle(x,S):
 return max([F(0)]+[old.gap(x,k,S)[0]for k in x if k not in S])
def menus(x,k):
 ends=weights(dim(x))[1:];M={}
 for S in combinations(x,k):
  v=[loss(x,choose(x,S,w),w)for w in ends]
  M[S]=(oracle(x,S),max(v),sum(v),-sum(sum(x[m]) for m in S))
 def best(index):
  rule=lambda s:tuple(M[s][i]for i in index)
  win=min(M,key=lambda s:(rule(s),s))
  return win,sum(rule(s)==rule(win)for s in M)
 mean=tuple(sorted(sorted(x,key=lambda m:priority(x,m))[:k]))
 assert M[mean][3]==min(t[3]for t in M.values())
 return M,{'robust':best([0,3]),'endpoint':best([1,2,3]),'average':(mean,sum(M[s][3]==M[mean][3]for s in M))}
def cells(x,S):
 # Any strict preference needed for a tie priority is imposed by a shared positive slack.
 # Normalize sum(w)<=1. A positive objective rescales to sum(w)=1 by homogeneity.
 n=dim(x)
 for m in S:
  rivals=[q for q in S if q!=m];constraints=[div(x[q],x[m])for q in rivals]
  strict=[int(priority(x,q)<priority(x,m))for q in rivals]
  b=[0]*len(rivals)+[1]
  if any(strict):
   u,_,z=old.simplex([list(v)+[j]for v,j in zip(constraints,strict)]+[[1]*n+[0]],b,[0]*n+[1])
   if z<=0:continue
   interior=u[:n]
  else:
   interior,_,z=old.simplex(constraints+[[1]*n],b,[1]*n)
   if z==0:continue
  assert sum(interior)==1 and choose(x,S,interior)==m
  yield m,constraints+[[1]*n],b,interior
def face_witness(x, S, m, delta, optimum, vertex):
    """Return a rational weight in the actual choice region on the optimal face.

    Nonnegative weights have sum <= 1 here. The row (optimum - delta)
    imposes delta @ w >= optimum * sum(w), homogeneous even at the origin.
    Positive strict slack permits rescaling to sum 1. If no strict comparison
    is needed, the original closure maximiser is already a witness.
    """
    if choose(x, S, vertex) == m:
        return vertex
    n = dim(x)
    rows = [list(div(x[q], x[m])) + [int(priority(x, q) < priority(x, m))]
            for q in S if q != m]
    rows += [[optimum - a for a in delta] + [0], [1] * n + [0]]
    sol, _, slack = old.simplex(rows, [0] * (len(rows) - 1) + [1], [0] * n + [1])
    if slack == 0:
        return None
    total = sum(sol[:-1])
    w = [a / total for a in sol[:-1]]
    old.require(total > 0 and choose(x, S, w) == m and dot(delta, w) == optimum,
                'Invalid attainment witness')
    return w


def peak(x, y, S):
    """Maximise over closures, then test attainment over the union of optimal faces."""
    n = dim(x)
    best = F(0)
    faces = []
    for m, A, b, inside in cells(x, S):
        for alt in y:
            delta = div(y[alt], y[m])
            vertex, _, value = old.simplex(A, b, delta)
            if value == 0 or value < best:
                continue
            if value > best:
                faces.clear()
                best = value
            old.require(sum(vertex) == 1 and dot(x[m], vertex) ==
                        max(dot(x[q], vertex) for q in S), 'Invalid closure point')
            faces.append((m, alt, vertex, inside, delta))
    if not faces:
        w = inside = weights(n)[0]
        m = alt = choose(x, S, w)
        attained = True
    else:
        records = []
        for m, alt, vertex, inside, delta in faces:
            witness = face_witness(x, S, m, delta, best, vertex)
            records.append((witness is not None, m, alt,
                            witness if witness is not None else vertex, inside))
        attained, m, alt, w, inside = max(records)
    old.require(loss(y, m, w) == best, 'Invalid adverse point')
    probe = w
    if not attained:
        # The feasible source region contains the segment towards inside
        # except possibly w. Keep the published probe for scores on [0,1].
        width = max(abs(a - b) for a, b in zip(y[alt], y[m]))
        step = F(1, 10_000_000) / max(1, width)
        probe = [(1-step)*a + step*b for a, b in zip(w, inside)]
    near = loss(y, m, probe)
    old.require(choose(x, S, probe) == m and 0 <= best-near <= F(1, 1_000_000),
                'Invalid limiting witness')
    selection = max(dot(y[q], w) for q in S) - dot(y[m], w)
    old.require(0 <= selection <= best, 'Invalid loss decomposition')
    return best, dict(worst_exact=best, source_pick=m, target_best=alt,
                      weight_boundary=old.combo(w), attained=int(attained),
                      near_mix=old.combo(probe), near_loss=near,
                      absent_at_bound=best-selection, choice_at_bound=selection)


def main(dst):
 dst.mkdir();maps,pooled=panels()
 tmp={r['shortlist']:F(r['exact_regret'])for r in read('input/v4_menus.csv')if int(r['size'])<=3}
 match=0
 for k in [1,2,3]:
  for S in combinations(pooled,k):
   assert oracle(pooled,S)==tmp[old.combo(S)];match+=1
 assert match==len(tmp)==231
 chosen={};grids=[];score=[];plan=[]
 for name,x in maps.items():
  for m,row in x.items():
   for i,v in enumerate(row):score.append(dict(panel=name,method=m,axis=i+1,exact=v,value=float(v)))
  for k in [1,2,3]:
   M,z=menus(x,k)
   for S,v in M.items():grids.append(dict(source=name,k=k,menu=old.combo(S),minimax=v[0],max_endpoint=v[1],sum_endpoints=v[2],sum_scores=-v[3]))
   for r,(S,ties)in z.items():
    if k==1 and r!='average':continue
    chosen[name,k,r]=S
    plan.append(dict(source=name,k=k,rule=r,menu=old.combo(S),ties=ties,source_regret=M[S][0]))
 put(dst/'scores.csv',score);put(dst/'menus.csv',grids);put(dst/'choices.csv',plan)
 print('Committed',len(plan),'source-only choices, verified',match,'pooled losses',flush=True)
 results=[];wits=[];detail=[];diff=[]
 for u,v in [('2021','2022'),('2022','2021'),('K562','CH12-LX'),('CH12-LX','K562')]:
  x,y=maps[u],maps[v];n=dim(x)
  for k in (1,2,3):
   subset={}
   for rule in (['average'] if k==1 else ['robust','endpoint','average']):
    S=chosen[u,k,rule];z,wit=peak(x,y,S)
    base=dict(source=u,target=v,k=k,rule=rule,menu=old.combo(S))
    wits.append(dict(**base,**wit))
    errors=[]
    for j,w in enumerate(weights(n)):
     m=choose(x,S,w);l=loss(y,m,w);assert l<=z
     best=choose(y,y,w);q=choose(y,S,w)
     detail.append(dict(**base,axis=j,chosen=m,best_available=q,best_all=best,loss=l,absent=loss(y,q,w),selection=l-loss(y,q,w)))
     errors.append(l)
    o=oracle(y,S);assert o<=z
    values=dict(train=oracle(x,S),worst=z,perfect_in_menu=o,equal=errors[0],pure_average=sum(errors[1:])/n,absent=wit['absent_at_bound'],selection=wit['choice_at_bound'])
    subset[rule]=values
    results.append(dict(**base,**{a:float(b)for a,b in values.items()}))
   if k>1:
    for b in ['endpoint','average']:
     change={t:subset['robust'][t]-subset[b][t] for t in subset[b]}
     diff.append(dict(source=u,target=v,k=k,vs=b,same=int(chosen[u,k,'robust']==chosen[u,k,b]),**{t:float(z)for t,z in change.items()},worst_exact=change['worst']))
  print('graded',u,v,flush=True)
 for f,r in [('outcomes',results),('adverse',wits),('uses',detail),('contrast',diff)]:put(dst/(f+'.csv'),r)
if __name__=='__main__':main(Path(sys.argv[1]))
