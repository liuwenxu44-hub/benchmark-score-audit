"""Read the archived tables and derive precision certificates. Python >=3.10. Offline.
Usage from the evidence root: python3 -I -B check_tables.py . fresh_directory
No fitting and no changes to the original score tables, protocol or selector.
"""
from pathlib import Path
from fractions import Fraction as F
from decimal import Decimal, localcontext
from statistics import mean
from itertools import combinations
from hashlib import sha256
from collections import defaultdict
from zipfile import ZipFile
import csv,io,sys,json
if not __debug__: raise RuntimeError('Run with assertions enabled')
base,dst=map(Path,sys.argv[1:])
arc=ZipFile(base/'02_Original_sources/Public_Aggregate_Replay.zip')
A=base/'03_Replay/A'
assert arc.testzip() is None
for line in arc.read('SHA256SUMS.txt').decode().splitlines():
    checksum,rel=line.split(None,1)
    assert sha256(arc.read(rel)).hexdigest()==checksum
def read(b):return list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'))))
def rows(k):return read((A/(k+'.csv')).read_bytes())
def fixed(k):return read(arc.read(k+'.csv'))
def num(x,n=10):
    x=F(x)
    with localcontext() as c:
        c.prec=60
        return format(Decimal(x.numerator)/Decimal(x.denominator),f'.{n}f')
def key(r):return r['source'],int(r['k']),r['rule']
def index(rs):
    d={key(r):r for r in rs}
    assert len(d)==len(rs)==28
    return d
def exact(x):return str(x)
def match(a,b):return abs(F(a)-F(b))<F(1,10**15)
def dumpcsv(name,records):
    with (dst/(name+'.csv')).open('x',encoding='utf-8-sig',newline='')as file:
        csvout=csv.DictWriter(file,fieldnames=list(records[0]),lineterminator='\n')
        csvout.writeheader();csvout.writerows(records)
def dumpjson(name,data):
    with (dst/(name+'.json')).open('x',encoding='utf8')as file:
        json.dump(data,file,indent=2,ensure_ascii=False,default=exact)
        file.write('\n')
# Raw endpoints. Analyse each pair on its own support and again on its intersection.
def op(f):return json.loads((base/'03_Replay/input/op'/(f+'.json')).read_bytes(),parse_float=F)
methods={m['name'] for m in op('method_info') if m['type']=='method'}
conds={p['name']:p['datasets'] for p in op('op_config')['presets'] if 'datasets' in p}
tasks=sum([conds[n] for n in ('gex2adt','adt2gex','gex2atac','atac2gex')],[])
grid=defaultdict(dict)
observed=set()
for r in op('op_results'):
    if r['method_name'] not in methods:continue
    m=(r['method_name'],r['paramset_name']or'')
    pos=tasks.index(r['dataset_name'])
    assert (m,pos) not in observed
    observed.add((m,pos))
    if r['succeeded']:
        grid[m][pos]=r['metric_values'][r['metric_names'].index('mean_pearson_per_cell')]
assert len(observed)==176 and len(grid)==22 and sum(map(len,grid.values()))==141
raw=[]
for a,b in combinations(sorted(grid),2):
    x,y=grid[a],grid[b]
    if x.keys()==y.keys():continue
    share=sorted(x.keys()&y.keys())
    diff=mean(x.values())-mean(y.values())
    paired=mean(x[i]-y[i] for i in share) if share else ''
    raw.append(dict(left='|'.join(a).rstrip('|'),right='|'.join(b).rstrip('|'),different_names=int(a[0]!=b[0]),left_n=len(x),right_n=len(y),shared_n=len(share),shared_axes_1based=';'.join(str(i+1) for i in share),own_diff=diff,shared_diff=paired,reversal=int(diff*paired<0)if share else ''))
def count(n,different=False):
    v=[e['reversal']for e in raw if e['shared_n']>=n and (not different or e['different_names'])]
    return [sum(v),len(v)]
assert len(raw)==165 and count(1)==[44,156] and count(1,True)==[37,142]
assert [count(n)for n in (4,6,7,8)]==[[22,99],[12,83],[0,11],[0,0]]
released=fixed('leaderboards/results/A_official_view_summary')
assert len(released)==5 and sum(int(r['displayed_rows'])for r in released)==114 and all(r['replay']=='PASS'for r in released)
# Replay postprocessing. All losses and decompositions below refer to one vector at a time.
scores=defaultdict(lambda:defaultdict(list))
for r in rows('scores'):
    v=scores[r['panel']][r['method']]
    assert len(v)==int(r['axis'])-1
    v.append(F(r['exact']))
assert sum(len(v)for p in scores.values() for v in p.values())==250
def dot(v,w):return sum(x*y for x,y in zip(v,w,strict=True))
def evaluate(panel,w):
    assert min(w)>=0 and sum(w)==1
    return {m:dot(v,w)for m,v in scores[panel].items()}
def pick(panel,menu,w):
    x=evaluate(panel,w)
    return min(menu,key=lambda m:(-x[m],-mean(scores[panel][m]),m))
def components(panel,menu,m,w):
    x=evaluate(panel,w)
    B,M,C=max(x.values()),max(x[k]for k in menu),x[m]
    return (B-C,B-M,M-C)
out=index(rows('outcomes'));adv=index(rows('adverse'));chosen=index(rows('choices'))
cases=defaultdict(dict)
for r in rows('uses'):
    src,k,rule=t=key(r)
    tgt=out[t]['target']
    assert r['menu']==out[t]['menu'] and tgt==r['target']
    menu=r['menu'].split(';');axis=int(r['axis'])
    n=len(next(iter(scores[src].values())))
    w=[F(1,n)if axis==0 else F(i==axis)for i in range(1,n+1)]
    m=pick(src,menu,w)
    loss=components(tgt,menu,m,w)
    assert m==r['chosen'] and loss==tuple(F(r[f]) for f in ['loss','absent','selection'])
    assert axis not in cases[t]
    cases[t][axis]=loss
audit=[]
for t,r in out.items():
    src,k,rule=t
    v=adv[t];tgt=r['target'];g=cases[t];menu=r['menu'].split(';')
    assert len(menu)==k and r['menu']==v['menu']==chosen[t]['menu'] and set(scores[src])==set(scores[tgt])
    w=tuple(map(F,v['weight_boundary'].split(';')))
    a=tuple(map(F,v['near_mix'].split(';')))
    assert len(g)==len(w)+1
    m=v['source_pick']
    assert m in menu and pick(src,menu,a)==m
    own=evaluate(src,w);y=evaluate(tgt,w)
    assert own[m]==max(own[z]for z in menu) and y[v['target_best']]==max(y.values())
    assert components(tgt,menu,m,a)[0]==F(v['near_loss'])
    R,O,S=components(tgt,menu,m,w)
    assert R==O+S==F(v['worst_exact']) and O==F(v['absent_at_bound']) and S==F(v['choice_at_bound'])
    assert R>=max(l[0]for l in g.values())
    for field,value in zip(['worst','absent','selection','equal','pure_average'],[R,O,S,g[0][0],mean(g[i][0]for i in range(1,len(g)))],strict=True):
        assert match(r[field],value)
    at=pick(src,menu,w)
    if int(v['attained']):assert at==m
    if k>1:assert out[src,k,'robust']['menu']==out[src,k,'endpoint']['menu']
    audit.append(dict(source=src,target=tgt,unit='raw Pearson'if len(w)==4 else 'loop F1',k=k,rule=rule,menu=r['menu'],worst=num(R,8),equal=num(g[0][0],8),worst_exact=R,equal_exact=g[0][0],pure_max_exact=max(g[i][0]for i in range(1,len(g))),w=v['weight_boundary'],attained=v['attained'],pick_or_limit=m,target_best=v['target_best'],omission_here=O,selection_here=S,actual_pick_at_boundary=at,actual_loss_at_boundary=components(tgt,menu,at,w)[0]))
assert len(audit)==28 and sum(map(len,cases.values()))==210
assert all(z[0]==0 for z in cases['2021',2,'robust'].values())
fwd,rev=[next(r for r in audit if r['source']==p and r['k']==2 and r['rule']=='robust')for p in ['2021','2022']]
assert fwd['w']=='7/76;69/76;0;0' and rev['w']=='160/397;237/397;0;0'
assert fwd['attained']=='1' and fwd['worst_exact']==F(9381,760000) and fwd['omission_here']==0
assert rev['attained']=='0' and rev['actual_loss_at_boundary']==0 and rev['worst_exact']==F(28143,1985000)
# Fixed score perturbations. A positive margin or exclusion is strict. Near eligibility includes equality.
eps=F(1,1000)
gaps=[];sizes=[];near=[]
def signbound(panel,m,margin,floor=''):
    gaps.append(dict(panel=panel,floor=floor,method=m,gap=margin,classification='strict leader possible'if margin>0 else 'excluded' if margin<0 else 'tie only',delta_test='<'if margin else '=',radius_exact=abs(margin)/2,radius=num(abs(margin)/2,13)))
for v in fixed('hic/results/candidates'):
    signbound(v['panel'],v['method'],F(v['maximin_gap_exact']))
bounds=fixed('sensitivity/bounds')
menurows=fixed('sensitivity/lists')
for fl in ['0','1/200','1/100']:
    gs=[r for r in bounds if r['score']=='Pearson' and r['floor']==fl]
    assert len(gs)==11
    for v in gs:
        gap=F(v['exact_gap'])
        signbound('pooled Pearson',v['configuration'],gap,fl)
        ok=(gap>=-eps)
        assert ok==bool(int(v['near_0.001']))
        near.append(dict(floor=fl,method=v['configuration'],gap=gap,epsilon=eps,retain=int(ok),delta_test='<=' if ok else '<',radius_exact=abs(gap+eps)/2,radius=num(abs(gap+eps)/2,13)))
    for k in range(1,4 if fl=='0'else 3):
        options={v['shortlist']:F(v['exact_loss'])for v in menurows if v['floor']==fl and int(v['size'])==k}
        assert len(options)==[0,11,55,165][k]
        opt=min(options.values());S=[m for m,r in options.items() if r==opt]
        ok=(opt<=eps)
        b=abs(eps-opt)/2
        sizes.append(dict(floor=fl,k=k,lists=len(options),qualify=sum(x<=eps for x in options.values()),minimisers=' || '.join(S),loss_exact=opt,loss=num(opt),epsilon=eps,claim='archived list suffices'if ok else 'no qualifying list at k',delta_test='<='if ok else '<',radius_exact=b,radius=num(b,14)))
assert len(gaps)==51 and len(near)==33 and len(sizes)==7
assert [v['qualify']for v in sizes[:3]]==[0,0,2]
assert F('0.000000817')<sizes[4]['radius_exact']<F('0.000000818')
# Fixed menu only. Source choice needs its own margin. At ties the generic switch certificate is zero.
switches=[]
for panel,k,w in [('2021',2,[F(7,76),F(69,76),0,0]),('2022',2,[F(160,397),F(237,397),0,0]),('2021',3,[0,0,0,1]),('K562',2,[F(1,9)]*9),('CH12-LX',2,[F(1,9)]*9)]:
    v=out[panel,k,'robust'];target=v['target'];menu=v['menu'].split(';')
    m=pick(panel,menu,w);x=evaluate(panel,w)
    gap=x[m]-max(x[q]for q in menu if q!=m)
    R,O,T=components(target,menu,m,w)
    switches.append(dict(source=panel,target=target,k=k,w=';'.join(map(str,w)),source_pick=m,source_margin=gap,keep_pick='strictly below'if gap else 'no positive radius certified',source_radius=gap/2,radius=num(gap/2,12),target_loss=R,omission=O,selection=T))
assert all(s['source_margin']==0 for s in switches[:2]) and switches[2]['source_margin']==F('0.0038')
assert switches[3]['source_radius']>F('0.0005')
dst.mkdir(exist_ok=False)
for name,t in [('raw_pairs',raw),('replay',audit),('best_gap',gaps),('list_budget',sizes),('all_near',near),('member_switch',switches)]:
    dumpcsv(name,t)
result=dict(official_views=len(released),archived_display_rows=114,unequal_pairs=len(raw),raw_Pearson_reversals_and_n=count(1),across_names=count(1,True),decisions=len(audit),use_checks=sum(map(len,cases.values())),same_lists_of_eight=8,point_score_bounds=len(gaps),near_bounds=len(near),size_bounds=len(sizes),fixed_menu_switches=len(switches),post_review=True)
dumpjson('check',result)
print(json.dumps(result))
