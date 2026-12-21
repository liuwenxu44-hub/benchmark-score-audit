"""Verify seven pinned files and reconstruct record-level lookups without training any model."""
import argparse, csv, io, json, runpy, zipfile
from collections import defaultdict
from decimal import Decimal
from fractions import Fraction as F
from pathlib import Path
from xml.etree import ElementTree as ET
ROOT=Path(__file__).resolve().parent
FETCH=runpy.run_path(str(ROOT/'fetch_inputs.py'))
REPLAY=ROOT/'03_Replay'
COMMIT='a065cbb1e7a2ebfd1d0cefe2426f1c67977d347d'
METRIC='mean_pearson_per_cell'

def read(data):
    return list(csv.DictReader(io.StringIO(data.decode('utf-8-sig'))))
def save(path,rows):
    with path.open('x',newline='',encoding='utf-8') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
def sheet(book,index=1):
    with zipfile.ZipFile(io.BytesIO(book)) as zs:
        shared=[]
        if 'xl/sharedStrings.xml' in zs.namelist():
            shared=[''.join(x.itertext()) for x in ET.fromstring(zs.read('xl/sharedStrings.xml'))]
        xml=ET.fromstring(zs.read(f'xl/worksheets/sheet{index}.xml'))
        for row in xml.findall('.//{*}row'):
            result={}
            for c in row.findall('{*}c'):
                assert c.find('{*}f') is None
                key=c.get('r').rstrip('0123456789')
                val=c.findtext('{*}v')
                if c.get('t')=='s': val=shared[int(val)]
                if c.get('t')=='inlineStr': val=''.join(c.find('{*}is').itertext())
                result[key]=val
            yield int(row.get('r')),result

def screen(panel,vectors):
    report=[]
    for name, x in vectors.items():
        weak=[];strict=[]
        for other,y in vectors.items():
            if name==other: continue
            assert set(y)==set(x)
            gaps=[y[k]-x[k] for k in x]
            if min(gaps)>=0 and max(gaps)>0: weak.append(other)
            if min(gaps)>0:strict.append(other)
        report.append(dict(panel=panel,candidate=name,one_rival_strict_excludes=bool(strict),
                           conventional_Pareto_excludes=bool(weak),strict_rivals=' / '.join(sorted(strict)),
                           Pareto_rivals=' / '.join(sorted(weak))))
    return report

def build(folder,out):
    if out.exists(): raise FileExistsError(out)
    bundle={}
    items=FETCH['records'](True)
    for item in items:
        name=item['filename']
        bundle[name]=(folder/name).read_bytes()
        FETCH['validate'](item,bundle[name])
    cfg=json.loads(bundle['op_config.json'])
    rows=json.loads(bundle['op_results.json'],parse_float=Decimal)
    data={x['name']:x for x in json.loads(bundle['dataset_info.json'])}
    methods={x['name']:x for x in json.loads(bundle['method_info.json']) if x['type']=='method'}
    metric,=[x for x in json.loads(bundle['metric_info.json']) if x['name']==METRIC]
    assert metric['maximize'] and metric['component_name']=='correlation' and metric['commit']==COMMIT
    assert len(rows)==208 and len(data)==8
    panel=[]; bykey={}
    for axis,preset in enumerate(('gex2adt','adt2gex','gex2atac','atac2gex'),1):
        p,=[v for v in cfg['presets'] if v['name']==preset]
        assert len(p['datasets'])==2
        for year,ds in zip(('2021','2022'),p['datasets']):
            info=data[ds]
            assert year in ds and info['commit']=='missing-sha' and ds not in bykey
            bykey[ds]=(year,str(axis),preset)
            conflict=year=='2022'
            assert ('pbmc_' in ds)==conflict and ('In preparation' in str(info['references']))==conflict
            assert 'bone marrow' in info['summary'].lower()
            panel.append(dict(panel=year,axis=axis,preset=preset,direction=p['label'],dataset_name=ds,
                source_record=info['source_urls'][0],dataset_commit=info['commit'],split_id='Unreported',
                tissue_metadata='pbmc path vs bone marrow summary' if conflict else 'bmmc path and bone marrow summary',
                reference_status='In preparation in release' if conflict else 'Conference paper in release',
                metric=METRIC,task_version=metric['version'],metric_commit=metric['commit'],
                verified_from_scores='No donor, cell-partition or preprocessing verification'))
    hits=defaultdict(dict)
    for ix,x in enumerate(rows):
        key=x['method_name']+('|'+x['paramset_name'] if x['paramset_name'] else '')
        yy,axis,preset=bykey[x['dataset_name']]
        assert (yy,axis) not in hits[key]
        hits[key][yy,axis]=(ix,x,preset)
    original=read((REPLAY/'A/scores.csv').read_bytes())
    scores={(s['panel'],s['method'],s['axis']):F(s['exact']) for s in original if s['panel'] in ('2021','2022')}
    names=sorted({k[1] for k in scores})
    def eligible(d):
        return len(d)==8 and all(x['succeeded'] and METRIC in x['metric_names'] and
            x['metric_values'][x['metric_names'].index(METRIC)] is not None for _,x,_ in d.values())
    assert names==sorted(k for k,d in hits.items() if k.split('|')[0] in methods and eligible(d))
    assert len(names)==11 and len(scores)==88
    configs=[]; cells=[]
    for key in names:
        params=set()
        for (yy,axis),(ix,x,preset) in sorted(hits[key].items()):
            method=methods[x['method_name']]
            assert method['version']=='0.2.0' and method['commit']==COMMIT and set(x['run_exit_code'])=={0}
            idx=x['metric_names'].index(METRIC)
            component,=[c for c in x['metric_components'] if METRIC in c['metric_names']]
            assert component['component_name']==metric['component_name'] and component['succeeded']
            val=x['metric_values'][idx]
            assert F(val)==scores[yy,key,axis]
            params.add(json.dumps(x['paramset'],sort_keys=True,ensure_ascii=False))
            cells.append(dict(panel=yy,axis=axis,preset=preset,configuration=key,dataset_name=x['dataset_name'],
                 results_index0=ix,metric_index0=idx,mean_pearson_per_cell=str(val),exact=str(F(val))))
        assert len(params)==1
        configs.append(dict(configuration=key,method_name=x['method_name'],paramset_name=x['paramset_name'] or 'null',
                rows=len(hits[key]),match='ID and recorded settings' if x['paramset'] is not None else 'Method ID only',
                recorded_parameters=params.pop(),task_version=method['version'],task_commit=method['commit'],
                implementation=method['link_implementation'],container_tag=method['link_container_image'],
                fitted_model='Unverified'))
    assert sum(r['recorded_parameters']!='null' for r in configs)==6
    mtx={}
    for r in read((REPLAY/'input/v4_means.csv').read_bytes()):
        m=r.pop('configuration')
        mtx[m]={k:F(v) for k,v in r.items()}
        for axis,k in enumerate(('gex2adt','adt2gex','gex2atac','atac2gex'),1):
            assert mtx[m][k]==sum(scores[y,m,str(axis)] for y in ('2021','2022'))/2
    screens=screen('Open Problems pooled',mtx)
    with zipfile.ZipFile(FETCH['ARCHIVE']) as nested:
        hi=(REPLAY/'input/hic.csv').read_bytes()
        assert hi==nested.read('hic/inputs/s5_loop_f1.csv')
        cross=read(nested.read('leaderboards/evidence/panda_rank_crosswalk.csv'))
        published=read(nested.read('panda/external_qwk.csv'))
    with zipfile.ZipFile(io.BytesIO(bundle['supplementary_material_bbag667.zip'])) as z:
        raw=dict(sheet(z.read('Table_S5_Loop_Detection_Performance_bbag667.xlsx'),2))
    h=defaultdict(lambda:defaultdict(dict))
    for r in read(hi):
        rawrow=raw[int(r['s5_score_cell'][1:])]
        assert r['s5_score_cell'].startswith('F')
        assert (rawrow['A'],F(rawrow['B']),rawrow['C'],rawrow['F'])==(r['panel'],F(r['depth_m']),r['method'],r['loop_f1_stored'])
        h[r['panel']][r['method']][r['depth_m']]=F(rawrow['F'])
    assert len(read(hi))==162 and set(h)=={'K562','CH12-LX'}
    for panel_id,mat in h.items():
        assert len(mat)==9 and all(len(v)==9 for v in mat.values())
        screens.extend(screen(panel_id,mat))
    assert len(screens)==29 and all(r['one_rival_strict_excludes']==r['conventional_Pareto_excludes'] for r in screens)
    assert [r['candidate'] for r in screen('boundary',{'A':{1:1,2:1},'B':{1:1,2:0}}) if not r['one_rival_strict_excludes'] and r['conventional_Pareto_excludes']]==['B']
    pan=[];qwk={s['original_rank']:s for s in published}
    table=list(sheet(bundle['panda_aggregate.xlsx']))
    for row in cross:
        rank=row['original_rank']; label=row['ext_data_7_team_label']
        for cohort,k in [('US','us_qwk'),('EU','europe_qwk')]:
            (n,r),=[(n,r) for n,r in table if r['B']==cohort+' external validation set' and r['C']==label]
            expected=Decimal(qwk[rank][k])
            assert abs(Decimal(r['D'])-expected)<=Decimal('1e-12')
            pan.append(dict(rank=rank,team=label,cohort=cohort,cell='D'+str(n),qwk=str(expected),
                     rank_link='Inferred by elimination' if rank=='28' else 'Archived crosswalk'))
    assert len(pan)==len({r['cell'] for r in pan})==30
    out.mkdir()
    for f,rr in [('panels',panel),('configurations',configs),('cells',cells),('dominance',screens),('panda',pan),('sources',items)]:
        save(out/(f+'.csv'),rr)
    print('Seven file hashes verified. Open Problems: 88 scores, 44 means, 6 explicit settings, 5 method identifiers only.')
    print('Hi-C: 162 exact text matches. PANDA: 30 QWK values. Rank 28 remains inferred. Screen labels checked for 29 candidates.')
if __name__=='__main__':
    if not __debug__: raise SystemExit('Use Python with assertions enabled.')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('inputs',type=Path)
    p.add_argument('new_output',type=Path)
    a=p.parse_args()
    build(a.inputs,a.new_output)
