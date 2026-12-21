"""Standard library tests. No network, all scratch data in a private temporary directory."""
import csv, json, sys, tempfile, unittest
from fractions import Fraction as F
from itertools import product
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
import audit_table as api
from audit_table import rp

def row(*a):return tuple(map(F,a))
def swap(x):return {k:v[::-1]for k,v in x.items()}
def peak(x,y):
    z,r=rp.peak(x,y,tuple(x))
    p=row(*r['near_mix'].split(';'))
    assert rp.loss(y,rp.choose(x,x,p),p)==r['near_loss']
    return z,r['attained'],row(*r['weight_boundary'].split(';'))

class Face(unittest.TestCase):
    def test_nonunique_face(self):
        x={'a':row(1,0),'b':row(0,'1/2')}; y={'a':row(1,1),'b':row(0,0)}
        for a,b in [(x,y),(swap(x),swap(y))]:
            val,t,w=peak(a,b)
            self.assertEqual((val,t,rp.choose(a,a,w)),(1,1,'b'))
            self.assertEqual(rp.loss(b,'b',w),1)
        self.assertEqual(peak(x,y)[2],row(0,1))
    def test_unattained(self):
        x={'a':row(1,0),'b':row(0,'1/2')}; y={'a':row(1,0),'b':row(0,0)}
        self.assertEqual(peak(x,y),(F(1,3),0,row('1/3','2/3')))
        self.assertEqual(peak(swap(x),swap(y)),(F(1,3),0,row('2/3','1/3')))
    def test_lexical_priority_and_mean_priority(self):
        for name,u,v,flag in [('a',1,'1/2',0),('z',1,'1/2',0),('a',1,1,0),('z',1,1,1)]:
            x={name:row(u,0),'b':row(0,v)}
            y={name:row(1,0),'b':row(0,0)}
            self.assertEqual(peak(x,y)[:2],(F(v)/(F(u)+F(v)),flag))
    def test_zero_and_identical_rows(self):
        a={'a':row(2,2),'b':row(2,2)}
        self.assertEqual(peak(a,a)[:2],(0,1))
        self.assertEqual(peak(a,{'a':row(0,0),'b':row(7,9)})[:2],(9,1))
    def test_equal_suprema_different_faces(self):
        x={'a':row(1,0),'b':row(0,1)}
        y={'a':row(1,0),'b':row(0,0),'c':row(0,'1/4')}
        # b misses a limiting loss 1/2, c is an unlisted target alternative.
        val,r=rp.peak(x,y,tuple(x))
        self.assertEqual((val,r['attained']),(F(1,2),0))
        y['c']=row('3/2','-1/2')
        val,r=rp.peak(x,y,tuple(x))
        self.assertEqual((val,r['attained']),(F(1,2),1))
    def test_exhaustive_two_by_two_binary(self):
        # Source choices are constant on open intervals cut by 0, 1/2 and 1.
        # Check true values at endpoints and midpoint of each interval, plus both limits.
        for v in product((0,1),repeat=8):
            x={'a':row(*v[:2]),'b':row(*v[2:4])}
            y={'a':row(*v[4:6]),'b':row(*v[6:])}
            def value(A,m,t):return t*A[m][0]+(1-t)*A[m][1]
            def pick(t):return min(x,key=lambda m:(-value(x,m,t),-sum(x[m]),m))
            def at(c,t):return max(value(y,m,t)for m in y)-value(y,pick(c),t)
            observed=max(at(t,t)for t in [F(i,4)for i in range(5)])
            lim=max(at(F(i,4),F(j,4))for i in (1,3)for j in (i-1,i+1))
            self.assertEqual(peak(x,y)[:2],(max(observed,lim),int(observed>=lim)),v)

class Protocol(unittest.TestCase):
    def setUp(self):
        self.dir=tempfile.TemporaryDirectory()
        self.addCleanup(self.dir.cleanup)
        self.s=Path(self.dir.name)/'s.csv'; self.t=self.s.with_name('t.csv')
        self.spec=dict(tasks=['x','y'],mode='joint',metric='M',direction='min',budget=2)
        self.data=[('a','x','scored',0),('a','y','scored',10),('b','x','scored',10),('b','y','scored',0)]
        self.write(self.s,self.data)
    def write(self,path,rows):
        with path.open('w',newline='')as f:
            w=csv.writer(f);w.writerow(api.FIELDS)
            for m,t,status,score in rows:w.writerow((m,t,'M','min',status,score))
    def runone(self,**kw):
        return api.audit(self.s,dict(self.spec,**kw))['results'][0]
    def test_scale_min_zero_and_negative(self):
        a=self.runone(weights={'x':1,'y':0})
        self.assertEqual(a['co_leaders'],['a'])
        self.assertEqual(a['leaders']['a']['gap'],10)
        self.assertEqual(a['sampling_stability'],'unknown')
        self.assertIsNone(a['deployment_recommendation'])
        self.write(self.s,self.data[:3]+[('b','y','scored',-40)])
        self.assertEqual(self.runone(weights={'x':0,'y':1})['leaders']['b']['gap'],50)
    def test_missing_and_separate(self):
        self.write(self.s,self.data[:-1]+[('b','y','error',''),('c','y','scored',3)])
        self.assertEqual(self.runone()['state'],'stop_insufficient_common_coverage')
        groups=api.audit(self.s,dict(self.spec,mode='separate'))['results']
        self.assertEqual([g['eligible']for g in groups],[['a','b'],['a','c']])
        self.assertEqual(self.runone(metric='F1')['state'],'stop_endpoint_or_task_absent')
    def test_reject(self):
        for changes in [dict(floor='0.51'),dict(weights={'x':1}),dict(tolerance=-1),
                        dict(weights={'x':1,'y':0},floor=0),dict(budget=0),dict(direction='max')]:
            with self.assertRaises(ValueError): self.runone(**changes)
        for end in [self.data[0],('c','x','unknown',0),('c','x','scored','NaN')]:
            self.write(self.s,self.data+[end])
            with self.assertRaises(ValueError): self.runone()
    def test_boundaries(self):
        self.assertEqual(self.runone(floor='1/2')['co_leaders'],['a','b'])
        self.assertEqual(self.runone(tolerance=0)['minimum_precision'],'stored_only')
        self.assertEqual(self.runone(tolerance=0,delta=0)['minimum_precision'],'certified')
        self.assertEqual(self.runone(tolerance=0,budget=1,delta=0)['minimum_precision'],'certified_no_list_in_budget')
        self.assertEqual(self.runone(budget=3)['state'],'stop_budget_exceeds_eligible_count')
        self.assertEqual(api.precision(F(3),F(5),F(1)),'certified_pass')
        self.assertEqual(api.precision(F(7),F(5),F(1)),'unresolved')
        self.assertEqual(api.precision(F(8),F(5),F(1)),'certified_fail')
    def test_target_is_evaluation_only(self):
        self.write(self.t,[('a','x','scored',12),('a','y','scored',12),('b','x','scored',0),('b','y','scored',0)])
        for opts in [{},{'floor':'0.01'},{'weights':{'x':'1/2','y':'1/2'}}]:
            case=api.audit(self.s,dict(self.spec,**opts),self.t)['results'][0]
            self.assertEqual(case['sizes'],self.runone(**opts)['sizes'])
            self.assertEqual(case['replay']['total_supremum'],12)
            self.assertEqual(case['replay']['selection'],12)
            self.assertTrue(case['replay']['attained'])

if __name__=='__main__':unittest.main(verbosity=2)
