"""Independent, normalized optimal-face check. Requires SciPy (HiGHS)."""
import csv, json
from fractions import Fraction as F
from pathlib import Path
import scipy
from scipy.optimize import linprog

D=Path(__file__).resolve().parents[1]/'03_Replay'/'A'
def rows(name):
    with (D/name).open(encoding='utf-8-sig')as f:return list(csv.DictReader(f))
P={}
for r in rows('scores.csv'):
    row=P.setdefault(r['panel'],{}).setdefault(r['method'],[])
    assert int(r['axis'])==len(row)+1
    row.append(F(r['exact']))
def dot(x,w):return sum(a*b for a,b in zip(x,w,strict=True))
def pick(X,S,w):return min(S,key=lambda m:(-dot(X[m],w),-sum(X[m]),m))
def loss(Y,m,w):return max(dot(q,w)for q in Y.values())-dot(Y[m],w)
def diff(a,b):return [float(v-z)for v,z in zip(a,b,strict=True)]
checks=[]
n_lp=0
for r in rows('adverse.csv'):
    X=P[r['source']]; Y=P[r['target']]; S=r['menu'].split(';')
    val=F(r['worst_exact']); n=len(next(iter(X.values())))
    observed=bool(int(r['attained']))
    w=list(map(F,r['weight_boundary'].split(';')))
    probe=list(map(F,r['near_mix'].split(';')))
    assert all(len(v)==n and min(v)>=0 and sum(v)==1 for v in (w,probe))
    assert loss(Y,r['source_pick'],w)==val
    assert (loss(Y,pick(X,S,w),w)==val)==observed
    assert pick(X,S,probe)==r['source_pick']
    assert loss(Y,r['source_pick'],probe)==F(r['near_loss']) and 0<=val-F(r['near_loss'])<=F(1,1000000)
    feasible=[]; largest=None
    # Use sum(w)=1 and exact level equality, t in [0,1]. Unlike the primary
    # algorithm, test *every* pair at the recorded value without prefiltering.
    priority=lambda m:(-sum(X[m]),m)
    for m in S:
        A=[diff(X[q],X[m])+[int(priority(q)<priority(m))]for q in S if q!=m]
        for a in Y:
            n_lp+=1
            out=linprog([0]*n+[-1],A_ub=A or None,b_ub=[0]*len(A)if A else None,
                A_eq=[[1]*n+[0],diff(Y[a],Y[m])+[0]],b_eq=[1,float(val)],
                bounds=[(0,1)]*(n+1),method='highs',
                options={'primal_feasibility_tolerance':1e-10,'dual_feasibility_tolerance':1e-10})
            if out.status==2:continue
            assert out.success,out.message
            slack=out.x[-1]
            largest=max(slack,largest if largest is not None else -1)
            if slack>1e-9:feasible.append((m,a))
            elif slack>1e-10:raise ValueError('Numerically ambiguous slack')
    assert largest is not None and bool(feasible)==observed,r
    checks.append(dict(source=r['source'],target=r['target'],k=int(r['k']),rule=r['rule'],
        recorded=observed,independent=bool(feasible),max_slack=float(largest),witness_pairs=feasible))
assert len(checks)==28 and sum(not v['independent']for v in checks)==8
print(json.dumps(dict(scipy=scipy.__version__,LPs=n_lp,matched=len(checks),unattained=8,rows=checks),indent=2))
