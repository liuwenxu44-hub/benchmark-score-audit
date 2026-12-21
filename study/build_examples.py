"""Rebuild only the input/output examples in a new directory. Standard library."""
import sys, csv, json
from pathlib import Path
from fractions import Fraction as F
from decimal import Decimal
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import audit_table as api
from audit_table import lp

def number(z):
    s=format(Decimal(z.numerator)/Decimal(z.denominator),'f')
    return s if F(s)==z else str(z)

def write(path, obj):
    with path.open('x',encoding='utf8') as f:
        f.write(json.dumps(obj,ensure_ascii=False,indent=2,default=str)+'\n')

def table(path, tasks, data):
    with path.open('x',encoding='utf8',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(api.FIELDS)
        for m,row in sorted(data.items()):
            for axis,z in zip(tasks,row,strict=True):
                status='scored' if isinstance(z,F) else {'NA':'unscored','error':'error','exit140':'error'}[z]
                w.writerow([m,axis,lp.METRIC,'max',status,number(z) if isinstance(z,F) else ''])

def build(dst):
    dst.mkdir()
    lp.BASE=HERE/'03_Replay/input'
    raw=lp.load(lp.BASE/'op')
    def run(file, name, tasks, budget, **options):
        p=dict(tasks=list(tasks),mode='joint',metric=lp.METRIC,direction='max',budget=budget,**options)
        write(dst/(name+'.json'),p)
        out=api.audit(dst/(file+'.csv'),p)
        write(dst/(name+'.result.json'),out)
        return out['results'][0]
    tasks=['GEX_ADT_2021','GEX_ADT_2022']
    table(dst/'rna.csv',tasks,{m:row[:2] for m,row in raw.items()})
    e=run('rna','equal',tasks,1,weights=dict(zip(tasks,['1/2','1/2'])))
    b=run('rna','boundary',tasks,1,weights=dict(zip(tasks,['73/80','7/80'])))
    a=run('rna','unknown',tasks,2)
    assert len(e['eligible'])==20 and e['co_leaders']==['ss_opm']
    assert e['scores_at_weights']['ss_opm']==F('0.7132') and e['scores_at_weights']['senkin_tmp']==F('0.7099')
    assert b['co_leaders']==['senkin_tmp','ss_opm']
    assert [m for m,j in a['leaders'].items()if j['gap']>=0]==b['co_leaders']
    assert a['sizes'][-1]['worst_retention_loss']==0
    # Keep the 11 complete configurations and change each stored condition BEFORE averaging.
    scores=lp.restrict(raw,range(8))
    def means(q):
        return {m:tuple((z[j]+z[j+1])/2 for j in range(0,8,2))for m,z in q.items()}
    base=means(scores)
    assert base=={r['configuration']:tuple(F(r[t]) for t in lp.DIR)
                   for r in api.rp.read(lp.BASE/'v4_means.csv')}
    delta=F('0.000049')
    sign={'ss_opm':-1,'novel':-1,'cellmapper_scvi|cellmapper_gauss_all_genes':1}
    shifted={m:tuple(v+sign.get(m,0)*delta for v in z)for m,z in scores.items()}
    adjusted=[]
    for m,row in scores.items():
        for j,z in enumerate(row):
            after=shifted[m][j]
            assert round(after,4)==z and abs(after-z)<=delta
            adjusted.append([m,lp.DIR[j//2],2021+j%2,number(z),number(after),number(round(after,4))])
    assert sum(r[3]!=r[4]for r in adjusted)==24
    with (dst/'rounding.csv').open('x',encoding='utf8',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['configuration','direction','condition','stored','hypothetical','rounded_to_four'])
        w.writerows(adjusted)
    table(dst/'pooled.csv',lp.DIR,base)
    table(dst/'perturbed.csv',lp.DIR,means(shifted))
    f=run('pooled','floor',lp.DIR,2,floor='1/200',tolerance='0.001',delta=number(delta))
    g=run('perturbed','shifted',lp.DIR,2,floor='1/200',tolerance='0.001')
    h=run('pooled','unrestricted',lp.DIR,3,tolerance='0.001',delta=number(delta))
    before=f['sizes'][1]; after=g['sizes'][1]
    assert before['checked']==after['checked']==55
    assert before['worst_retention_loss']==F(10383,10400000)
    assert before['sufficient_radius']==F(17,20800000)
    assert before['qualifying']==1 and before['precision']=='unresolved'
    assert after['worst_retention_loss']==before['worst_retention_loss']+2*delta
    assert after['qualifying']==0 and g['minimum_within_budget'] is None
    assert h['minimum_within_budget']==3 and h['minimum_precision']=='certified'
    assert len(h['all_possible_near'])==5
    print(json.dumps(dict(eligible_RNA=len(e['eligible']),equal=e['co_leaders'],boundary=b['co_leaders'],
        stored=before,perturbed=after,rounded_cells=len(adjusted),changed_cells=24,
        no_floor=[h['minimum_within_budget'],h['minimum_precision'],len(h['all_possible_near'])]),default=str,indent=2))
if __name__=='__main__':
    if len(sys.argv)!=2:raise SystemExit('Usage: python3 -I -B build_examples.py NEW_DIRECTORY')
    build(Path(sys.argv[1]))
