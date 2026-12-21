"""Round-trip every real source/target swap through the generic CSV interface."""
import csv, tempfile, sys, json
from fractions import Fraction as F
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
import audit_table as api

def rows(name):
    with (ROOT/'03_Replay/A'/name).open(encoding='utf-8-sig')as f:return list(csv.DictReader(f))

def run(dst):
    scores=rows('scores.csv')
    checks=[]
    for r in rows('adverse.csv'):
        if r['rule']!='robust':continue
        st=r['source'];tt=r['target'];k=int(r['k'])
        tasks=['task_'+str(j+1)for j in range(4 if st in ('2021','2022') else 9)]
        metric='Pearson'if len(tasks)==4 else 'loop_F1'
        spec=dict(tasks=tasks,mode='joint',metric=metric,direction='max',budget=k)
        paths=[]
        for panel in [st,tt]:
            p=dst/(panel+'_'+str(len(checks))+'.csv')
            with p.open('x',newline='')as f:
                w=csv.writer(f)
                w.writerow(api.FIELDS)
                for row in reversed(scores):
                    if row['panel']==panel:
                        w.writerow([row['method'],'task_'+row['axis'],metric,'max','scored',row['exact']])
            paths.append(p)
        result=api.audit(paths[0],spec,paths[1])['results'][0]
        cross=result['replay']
        assert cross['source_menu']==sorted(r['menu'].split(';'))
        assert cross['total_supremum']==F(r['worst_exact'])
        assert cross['attained']==bool(int(r['attained']))
        assert cross['selection']+cross['omission']==cross['total_supremum']
        assert 0<=cross['total_supremum']-cross['loss_at_checkable_weights']<=F(1,10**6)
        checks.append(dict(source=st,target=tt,k=k,**cross))
    assert len(checks)==8
    return checks
if __name__=='__main__':
    with tempfile.TemporaryDirectory()as temp:print(json.dumps(run(Path(temp)),default=str,indent=2))
