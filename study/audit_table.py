"""Exact, conditional audit of one long-format CSV. No third-party dependencies.
An optional second panel is used only for retrospective replay.
"""
import argparse
import csv
import json
import sys
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / '03_Replay' / 'src'))
import replay as rp
import decision as lp

FIELDS = ('configuration', 'task', 'metric', 'direction', 'status', 'score')
MISSING = {'absent', 'unscored', 'error', 'not_applicable', 'unknown'}
ZERO = F(0)

def validate(condition, reason):
    if not condition:
        raise ValueError(reason)

def scalar(value):
    validate(isinstance(value, (str, int, F)) and not isinstance(value, bool),
             'Supply a decimal string, integer or fraction')
    try:
        return F(value)
    except (ValueError, ZeroDivisionError):
        raise ValueError('Not a finite rational score or parameter: '+str(value))

def config(raw):
    required = {'tasks', 'mode', 'metric', 'direction', 'budget'}
    validate(isinstance(raw,dict) and required <= raw.keys(), 'Required fields: '+', '.join(sorted(required)))
    validate(set(raw) <= required | {'weights','floor','tolerance','delta','min_candidates'},
             'Unknown options in specification')
    p = dict(raw)
    tasks = p['tasks']
    validate(isinstance(tasks,list) and tasks and all(isinstance(t,str) and t and t==t.strip() for t in tasks)
             and len(set(tasks))==len(tasks),'Provide distinct, nonempty task names')
    validate(p['mode'] in ('joint','separate'), 'mode must be joint or separate')
    validate(isinstance(p['metric'],str) and p['metric'].strip() and p['direction'] in ('max','min'),
             'Provide a metric with direction max or min')
    p.setdefault('min_candidates',2)
    for name,lower in [('budget',1),('min_candidates',2)]:
        validate(type(p[name]) is int and p[name]>=lower, f'{name} must be an integer >= {lower}')
    validate(not ('weights' in p and 'floor' in p), 'Choose weights or floor, never both')
    if p['mode']=='separate':
        validate('weights' not in p and 'floor' not in p,'Separate task choices have no cross-task weights')
    p['floor']=scalar(p.get('floor',0))
    validate(0<=len(tasks)*p['floor']<=1,'Infeasible uniform lower weight bound')
    if 'weights' in p:
        w=p['weights']
        validate(isinstance(w,dict) and set(w)==set(tasks),'Specify every weight by task')
        p['weights']=[scalar(w[t]) for t in tasks]
        validate(sum(p['weights'])==1 and min(p['weights'])>=0, 'Weights must be nonnegative and sum to one')
    for key in ('tolerance','delta'):
        if key in p:
            p[key]=scalar(p[key])
            validate(p[key]>=0,key+' must be nonnegative')
    return p

def load_table(path,p):
    rows={}
    with Path(path).open(encoding='utf-8-sig',newline='') as stream:
        rd=csv.DictReader(stream)
        validate(tuple(rd.fieldnames or ())==FIELDS,'Expected header '+','.join(FIELDS))
        for line,row in enumerate(rd,2):
            validate(None not in row and None not in row.values(),f'Column count at line {line}')
            m,t,metric,d,status,value=(row[f].strip() for f in FIELDS)
            validate(m and t and metric and d in ('max','min'),f'Invalid identifiers or direction at {line}')
            if metric!=p['metric'] or t not in p['tasks']:
                continue
            validate(d==p['direction'],f'Inconsistent metric direction at {line}')
            validate((m,t) not in rows,f'Duplicate configuration and task at {line}')
            if status=='scored':
                score=scalar(value)
                rows[m,t]=score if d=='max' else -score
            else:
                validate(status in MISSING and not value,f'Check missing state and score at {line}')
                rows[m,t]=status
    return rows

def domain(x,weights,floor):
    """Map a fixed or floor-constrained domain onto an ordinary simplex."""
    if weights is not None:
        return {m:(rp.dot(v,weights),) for m,v in x.items()}
    n=rp.dim(x)
    return {m:tuple(floor*sum(v)+(1-n*floor)*z for z in v)for m,v in x.items()}

def original(w,weights,floor):
    if weights is not None:
        return list(weights)
    return [floor+(1-len(w)*floor)*a for a in w]

def classify_leader(g,delta):
    kind='unique_possible' if g>0 else 'tie_only' if g==0 else 'excluded'
    if delta is None:
        precision='stored_only'
    elif not delta or abs(g)>2*delta:
        precision='certified'
    else:
        precision='unresolved'
    return kind,precision

def retained(x,S):
    return max([ZERO]+[lp.gap(x,i,S)[0]for i in x if i not in S])

def precision(loss,tol,delta):
    if tol is None:
        return 'no_tolerance'
    if delta is None:
        return 'stored_only'
    if loss+2*delta<=tol:
        return 'certified_pass'
    if loss-2*delta>tol:
        return 'certified_fail'
    return 'unresolved'

def run_group(s,t,tasks,p):
    names=sorted({k[0] for k in s}|({k[0]for k in t} if t is not None else set()))
    issues={}
    for m in names:
        reasons=[]
        for label,rows in [('source',s),('target',t)]:
            if rows is None:continue
            for task in tasks:
                value=rows.get((m,task),'absent')
                if isinstance(value,str):
                    reasons.append(dict(panel=label,task=task,status=value))
        if reasons:issues[m]=reasons
    ids=[m for m in names if m not in issues]
    result=dict(tasks=tasks,eligible=ids,excluded_for_coverage=issues,
                sampling_stability='unknown',deployment_recommendation=None)
    if not names or any(not any(isinstance(panel.get((m,k)),F)for m in names)
                        for panel in (s,t) if panel is not None for k in tasks):
        return dict(result,state='stop_endpoint_or_task_absent')
    if len(ids)<p['min_candidates']:
        return dict(result,state='stop_insufficient_common_coverage')
    if p['budget']>len(ids):
        return dict(result,state='stop_budget_exceeds_eligible_count')
    w=p.get('weights');floor=p['floor'];tol=p.get('tolerance');delta=p.get('delta')
    src={m:tuple(s[m,k]for k in tasks)for m in ids}
    x=domain(src,w,floor)
    result.update(state='conditional_audit_only',deployment_stop='requires_target_evidence_and_practical_margin',
                  score_precision='stored_only' if delta is None else 'bounded_perturbation',leaders={})
    for m in ids:
        rivals=[j for j in ids if j!=m]
        gap,point,mix=lp.gap(x,m,rivals)
        label,cert=classify_leader(gap,delta)
        record=dict(gap=gap,classification=label,precision=cert,
                    witness=original(point,w,floor),rival_mixture={j:a for j,a in zip(rivals,mix) if a})
        if tol is not None:
            record['possible_within_tolerance']=gap>=-tol
            record['near_precision']=precision(-gap,tol,delta)
        result['leaders'][m]=record
    if w is not None or len(tasks)==1 or floor*len(tasks)==1:
        sign=1 if p['direction']=='max' else -1
        result['scores_at_weights']={m:sign*x[m][0] for m in ids}
        result['co_leaders']=[m for m,rec in result['leaders'].items() if rec['gap']>=0]
    if tol is not None:
        result['all_possible_near']=[m for m,r in result['leaders'].items() if r['possible_within_tolerance']]
        result['all_near_precision']=('stored_only' if delta is None else 'unresolved' if any(
            r['near_precision']=='unresolved'for r in result['leaders'].values()) else 'certified')
        result['all_near_fits_budget_on_stored_scores']=len(result['all_possible_near'])<=p['budget']
    sizes=[]
    for k in range(1,p['budget']+1):
        best=None
        tied=ok=count=0
        for S in combinations(ids,k):
            count+=1
            loss=retained(x,S)
            if tol is not None and loss<=tol:ok+=1
            rank=(loss,-sum(sum(src[m])for m in S),S)
            if best is None or loss<best[0]:tied=0
            if best is None or loss<=best[0]:tied+=1
            if best is None or rank<best:best=rank
        loss,_,menu=best
        rec=dict(k=k,checked=count,optimum_count=tied,menu=list(menu),worst_retention_loss=loss,
                 precision=precision(loss,tol,delta))
        if tol is not None:
            rec.update(qualifying=ok,stored_pass=loss<=tol,sufficient_radius=abs(loss-tol)/2,
                       radius_operator='<=' if loss<=tol else '<')
        if delta is not None:
            rec['guaranteed_loss_interval']=[max(ZERO,loss-2*delta),loss+2*delta]
        sizes.append(rec)
    result['sizes']=sizes
    if tol is not None:
        first=next((z for z in sizes if z['stored_pass']),None)
        result['minimum_within_budget']=first['k'] if first else None
        result['retention_state']='no_feasible_list_in_budget' if not first else 'stored_threshold_met'
        result['minimum_precision']='stored_only' if delta is None else 'unresolved'
        if first and first['precision']=='certified_pass' and all(
            z['precision']=='certified_fail' for z in sizes[:first['k']-1]):
            result['minimum_precision']='certified'
        if first is None and sizes[-1]['precision']=='certified_fail':
            result['minimum_precision']='certified_no_list_in_budget'
    if t is not None:
        # The only target operation before the menu is fixed is the coverage check.
        y={m:tuple(t[m,k]for k in tasks)for m in ids}
        menu=sizes[-1]['menu']
        if w is not None:
            chosen=rp.choose(src,menu,w)
            z=rp.loss(y,chosen,w)
            best=rp.choose(y,ids,w)
            omission=rp.loss(y,rp.choose(y,menu,w),w)
            weights=w
            label=True
            near_weights=weights;near_loss=z
        else:
            z,info=rp.peak(x,domain(y,None,floor),menu)
            weights=original([F(a)for a in info['weight_boundary'].split(';')],None,floor)
            chosen=info['source_pick'];best=info['target_best']
            omission=info['absent_at_bound'];label=bool(info['attained'])
            near_weights=original([F(a) for a in info['near_mix'].split(';')],None,floor)
            near_loss=info['near_loss']
        result['replay']=dict(source_menu=menu,choice_or_limit=chosen,target_best=best,
            total_supremum=z,weights_or_limit=weights,attained=label,
            actual_choice_at_boundary=rp.choose(src,menu,weights),omission=omission,selection=z-omission,
            checkable_weights=near_weights,loss_at_checkable_weights=near_loss,
            perturbation_certificate='none_for_reselection')
    return result

def audit(path,spec,target=None):
    p=config(spec)
    x=load_table(path,p)
    y=None if target is None else load_table(target,p)
    groups=[p['tasks']]if p['mode']=='joint'else [[t]for t in p['tasks']]
    return dict(specification=spec,replay=target is not None,
                results=[run_group(x,y,t,p)for t in groups])

def unique(pairs):
    obj=dict(pairs)
    validate(len(obj)==len(pairs),'Duplicate specification key')
    return obj

if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('table');a.add_argument('spec')
    a.add_argument('--target',help='Optional table on the same scale and tasks')
    a.add_argument('--out',help='New JSON path. Otherwise output goes to stdout.')
    args=a.parse_args()
    try:
        spec=json.loads(Path(args.spec).read_text(encoding='utf-8-sig'),parse_float=F,object_pairs_hook=unique)
        text=json.dumps(audit(args.table,spec,args.target),default=str,ensure_ascii=False,indent=2)+'\n'
        if args.out:
            with open(args.out,'x',encoding='utf8')as f:f.write(text)
        else:print(text,end='')
    except (ValueError,OSError,csv.Error)as ex:a.error(str(ex))
