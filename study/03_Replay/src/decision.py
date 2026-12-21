"""Audit archived aggregate Pearson scores using rational arithmetic (Python 3.10+)."""
import argparse, csv, hashlib, json
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path

ROOT = Path(__file__).resolve().parent
BASE = ROOT / "leaderboards"
DIR = ("gex2adt","adt2gex","gex2atac","atac2gex")
METRIC = "mean_pearson_per_cell"
ONE = F(1)
def require(test, message):
    if not test:
        raise ValueError(message)
def combo(s):
    return ";".join(map(str,s))
def mean(x):
    x=list(x)
    return sum(x)/len(x)
def dot(x,y):
    return sum(a*b for a,b in zip(x,y))
def fixed(t):
    return format(float(t),".10f")
def write(file, header, rows):
    with file.open("w",encoding="utf-8",newline="") as out:
        w=csv.writer(out,lineterminator="\n")
        w.writerow(header.split())
        w.writerows(rows)
def load(folder):
    # Input integrity is checked before selecting a direction or a configuration.
    items = json.loads((BASE/"freeze/input_identity.json").read_bytes())["numeric_inputs"]
    for item in items:
        if not item["filename"].endswith(".json"):
            continue
        data=(folder/item["filename"]).read_bytes()
        require(hashlib.sha256(data).hexdigest()==item["sha256"], "Input hash mismatch: "+item["filename"])
    read=lambda file:json.loads((folder/file).read_bytes(),parse_float=F)
    methods={m["name"] for m in read("method_info.json") if m["type"]=="method"}
    require(any(m["name"]==METRIC and m["maximize"] for m in read("metric_info.json")),"Metric direction")
    ds={p["name"]:p["datasets"] for p in read("op_config.json")["presets"] if p["name"] in DIR}
    cond=[c for p in DIR for c in ds[p]]
    require(len(set(cond))==8 and all(str(2021+i%2) in d for i,d in enumerate(cond)),"Condition order")
    R={}
    for row in read("op_results.json"):
        k=row["method_name"]
        if k not in methods:
            continue
        if row["paramset_name"]:
            k+="|"+row["paramset_name"]
        col=cond.index(row["dataset_name"])
        r=R.setdefault(k,{})
        require(col not in r,"Duplicate key")
        if row["succeeded"]:
            r[col]=F(row["metric_values"][row["metric_names"].index(METRIC)])
        else:
            r[col]={(99,):"NA",(1,):"error",(140,):"exit140"}[tuple(row["run_exit_code"])]
    require(len(R)==22 and all(len(v)==8 for v in R.values()),"Incomplete status grid")
    return {k:tuple(R[k][j] for j in range(8)) for k in sorted(R)}
def restrict(X,indices):
    return {k:tuple(x[i] for i in indices) for k,x in X.items() if all(isinstance(x[i],F) for i in indices)}
def leaders(X,w):
    scores={k:dot(x,w) for k,x in X.items()}
    return [k for k,v in scores.items() if v==max(scores.values())]
def simplex(A,b,c):
    """Max c'x with Ax<=b, x>=0 and b>=0. Bland pivots. Return primal and dual."""
    n,m=len(c),len(b)
    tab=[[F(a) for a in row]+[F(i==j) for j in range(m)]+[F(b[i])] for i,row in enumerate(A)]
    tab.append([-F(a) for a in c]+[F(0)]*(m+1))
    basic=list(range(n,n+m))
    while True:
        col=next((k for k,v in enumerate(tab[-1][:-1]) if v<0),None)
        if col is None:
            break
        row=min((i for i in range(m) if tab[i][col]>0),key=lambda i:(tab[i][-1]/tab[i][col],basic[i]))
        basic[row]=col
        p=tab[row][col]
        tab[row]=[a/p for a in tab[row]]
        for i in range(m+1):
            if i!=row and tab[i][col]:
                p=tab[i][col]
                tab[i]=[a-p*q for a,q in zip(tab[i],tab[row])]
    x=[F(0)]*n
    for i,j in enumerate(basic):
        if j<n:
            x[j]=tab[i][-1]
    y=tab[-1][n:-1]
    require(min(x+y)>=0 and dot(c,x)==dot(b,y)==tab[-1][-1],"Duality gap")
    require(all(dot(row,x)<=d for row,d in zip(A,b)) and all(dot(col,y)>=v for col,v in zip(zip(*A),c)),"LP infeasible")
    return x,y,dot(c,x)
def gap(X,i,opponents):
    # Pick a shift strictly above every gap, including on user-supplied scales.
    # t = max sum z implies max_w min_j (x_i-x_j)'w = shift - 1/t.
    n=len(X[i])
    M=[[a-b for a,b in zip(X[i],X[j])] for j in opponents]
    shift=max(F(2), 1+max(map(max,M)))
    x,y,t=simplex([[shift-v for v in row] for row in M],[1]*len(M),[1]*n)
    w=[a/t for a in x]
    p=[a/t for a in y]
    g=shift-1/t
    require(sum(w)==sum(p)==1 and min(dot(r,w) for r in M)==g==max(dot(col,p) for col in zip(*M)),"Margin check")
    return g,w,p
def floor(X,k):
    # w = z + lambda * 1. The last variable is the common minimum weight.
    A=[[v-u for v,u in zip(X[m],X[k])] for m in X if m!=k]
    x,_,v=simplex([r+[sum(r)] for r in A]+[[1,1,1,1,4]],[0]*len(A)+[1],[0]*4+[1])
    w=[t+v for t in x[:-1]]
    require(sum(w)==1 and k in leaders(X,w) and min(w)==v,"Floor witness")
    return v,w
def shortlist(X,out,tol):
    # For S, swap the finite challenger maximum and the weight maximum.
    # A member of S can contribute no positive regret.
    optimum=[]; details=[]
    for n in range(1,5):
        best=None; winners=[]
        for S in combinations(X,n):
            peak=F(0); top=""; witness=[ONE,F(0),F(0),F(0)]
            for k in X:
                if k in S:
                    continue
                g,w,p=gap(X,k,S)
                if g>peak:
                    peak,top,witness=g,k,w
            require(max(dot(x,witness) for x in X.values())-max(dot(X[k],witness) for k in S)==peak,"Regret witness")
            rec=(n,combo(S),str(peak),fixed(peak),top,combo(witness))
            details.append(rec)
            if best is None or peak<best:
                best=peak; winners=[]
            if best==peak:
                winners.append(rec)
        optimum.extend(winners)
    header="size shortlist exact_regret decimal_regret outside_challenger witness_weights"
    write(out/"all_menus.csv",header,details)
    write(out/"minimax.csv",header,optimum)
    return min(int(row[0]) for row in optimum if F(row[2])<=tol)
def stability(full,X,out,tol):
    margins=[]; critical=[]; keep=[]
    cases={}
    for f in (F(0),F(1,100),F(1,40),F(1,10)):
        cases["floor_"+str(f)]={k:[f*sum(x)+(1-4*f)*v for v in x] for k,x in X.items()}
    for t in (F(3,5),F(7,10)):
        cases["first_share_"+str(t)]=collapse(full,t)
    cases["free_eight"]=full
    for mode,Z in cases.items():
        for k in Z:
            rivals=[j for j in Z if k!=j]
            g,w,p=gap(Z,k,rivals)
            if mode.startswith("floor_"):
                f=F(mode.split("_")[1])
                w=[f+(1-4*f)*v for v in w]
                require(dot(X[k],w)-max(dot(X[j],w) for j in rivals)==g,"Transformed gap")
            margins.append((mode,k,g,fixed(g),"unique" if g>0 else "tie_only" if g==0 else "excluded",combo(w),combo(j+"="+str(q) for j,q in zip(rivals,p) if q)))
            if mode=="floor_0":
                if g>=-tol:
                    keep.append(k)
                if g>=0:
                    f,v=floor(X,k)
                    critical.append((k,f,fixed(f),combo(v),combo(leaders(X,v))))
    write(out/"scenario_margins.csv","scenario configuration exact_gap decimal_gap status witness_weights rival_weights",margins)
    write(out/"common_floors.csv","configuration max_floor decimal_floor witness_weights tied_at_top",critical)
    return keep
def coverage(raw,out):
    def family(m):
        if not m: return "none"
        if m=={"NA"}: return "inapplicable_only"
        if "NA" in m: return "mixed"
        return "error_or_unknown_only"
    pairs=[]
    for a,b in combinations(raw,2):
        x,y=raw[a],raw[b]
        A={i for i,v in enumerate(x) if isinstance(v,F)}
        B={i for i,v in enumerate(y) if isinstance(v,F)}
        if A==B:
            continue
        H=A&B
        ga=mean(x[i] for i in A)-mean(y[i] for i in B) if A and B else None
        gh=mean(x[i]-y[i] for i in H) if H else None
        missing=lambda U:family({v[i] for v in (x,y) for i in U if isinstance(v[i],str)})
        pairs.append((a,b,len(H),ga,gh,int(ga*gh<0) if H else None,missing(range(8)),missing(A^B)))
    write(out/"coverage_audit.csv","a b n_shared own_gap shared_gap reversed missing_all missing_xor",pairs)
    totals=[]
    for t in range(1,9):
        eligible=[p for p in pairs if p[2]>=t]
        changes=sum(p[5] for p in eligible)
        totals.append((t,len(eligible),changes,str(F(changes,len(eligible))) if eligible else "undefined"))
    write(out/"coverage_floors.csv","minimum_shared unequal_pairs reversed reversal_fraction",totals)
    rev=[p for p in pairs if p[5]]
    rows=[]
    for k,label in ((6,"all_eight"),(7,"symmetric_difference")):
        h=Counter(p[k] for p in rev)
        rows.append((label,len(rev),h["inapplicable_only"],h["error_or_unknown_only"],h["mixed"]))
    write(out/"missing_scope.csv","scope reversed_pairs inapplicable_only error_or_unknown_only mixed",rows)
def collapse(Z,t=F(1,2)):
    return {k:[t*x[d]+(1-t)*x[d+1] for d in range(0,8,2)] for k,x in Z.items()}
def direction(raw,out,t):
    X=restrict(raw,[0,1])
    require(len(X)>=2,"No comparable menu")
    L={leaders(X,w)[0] for w in [(1,0),(0,1)]}
    require(len(L)==2,"Endpoints no longer distinct")
    others=set(X)-L
    require(all(X[a][d]>X[b][d] for a in L for b in others for d in [0,1]),"Third candidate may compete")
    a,b=leaders(X,(0,1))[0],leaders(X,(1,0))[0]
    intercept=X[a][1]-X[b][1]
    slope=X[a][0]-X[b][0]-intercept
    write(out/"gex_adt.csv","configuration raw_2021 raw_2022 mean complete_eight top_two_both",[(k,fixed(x[0]),fixed(x[1]),fixed(mean(x)),int(k in restrict(raw,range(8))),int(k in L)) for k,x in X.items()])
    return dict(eligible=len(X),contrast=[a,b],intercept=str(intercept),slope=str(slope),tie=str(-intercept/slope),weight_2021=str(t),leaders=leaders(X,(t,1-t)),gap=str(intercept+slope*t))
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--inputs",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--t",type=F,default=F(1,2),help="Weight on the GEX to ADT 2021 condition")
    p.add_argument("--tolerance",type=F,default=F(1,1000))
    p.add_argument("--direction-only",action="store_true")
    p.add_argument("--pair",nargs=2,metavar=("A","B"),help="Two configuration keys across all eight conditions")
    p.add_argument("--min-shared",type=int,default=1)
    args=p.parse_args()
    require(0<=args.t<=1 and args.tolerance>=0 and 1<=args.min_shared<=8,"Invalid weight, tolerance or coverage threshold")
    R=load(args.inputs)
    out=args.out
    require(not out.exists() or not any(out.iterdir()),"Supply an empty output directory")
    out.mkdir(parents=True,exist_ok=True)
    result={"GEX_to_ADT":direction(R,out,args.t)}
    if args.pair:
        a,b=args.pair
        require(a in R and b in R and a!=b,"Use two distinct non-control configuration keys")
        h=[i for i in range(8) if a in restrict(R,[i]) and b in restrict(R,[i])]
        decision="insufficient common scores"
        if len(h)>=args.min_shared:
            g=mean(R[a][i]-R[b][i] for i in h)
            decision="tie" if g==0 else a if g>0 else b
        result["pair"]={"scope":"retained subset only","candidates":args.pair,"minimum":args.min_shared,"retained":len(h),"choice":decision}
    if not args.direction_only:
        coverage(R,out)
        Z=restrict(R,range(8))
        X=collapse(Z)
        n=shortlist(X,out,args.tolerance)
        keep=stability(Z,X,out,args.tolerance)
        result["complete_menu"]={"eligible":len(X),"tolerance":str(args.tolerance),"min_size_covering_one":n,"all_possible_near_leaders":keep}
    s=json.dumps(result,indent=2)+"\n"
    (out/"decisions.json").write_text(s,encoding="utf-8",newline="\n")
    print(s,end="")
if __name__=="__main__":
    main()

