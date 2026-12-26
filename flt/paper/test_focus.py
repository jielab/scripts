"""Offline tests for the focused paper workflow. No participant or GWAS files required."""
import json
from pathlib import Path
import sys
import tempfile
import unittest


HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent/'sweet'), str(HERE.parent/'f'), str(HERE.parents[1]/'0f')]
import numpy as np
import pandas as pd
from genetic import FOCUS, TRAITS, quantities, inference, genetic
from run import dependency
from sensitivity import exact_from_frames
from models import prepare, DRINKS


from item_contrasts import joint_tests
from export import paired

def example(model):
    k = len(TRAITS[model])
    a = np.array([-.48, -.35, .32, .55, .43])[:k]
    R = np.diag(1-a*a)+np.outer(a,a)
    sd = np.linspace(.23,.46,k)
    m = k*(k+1)//2
    return R*np.outer(sd,sd), (np.eye(m)+.3)*1e-6

def save_model(folder, model):
    folder.mkdir(exist_ok=True, parents=True)
    s, v = example(model)
    names = TRAITS[model]
    pd.DataFrame(s,index=names,columns=names).to_csv(folder/'S.csv')
    pd.DataFrame(v).to_csv(folder/'V.csv',index=False,header=False)
    return s,v

class Focus(unittest.TestCase):
    def test_all_jacobians(self):
        for model in TRAITS:
            s,v = example(model)
            z = inference(s,v,model).set_index('contrast')
            self.assertTrue(z.status.eq('ok').all())
            self.assertIn(FOCUS[model],z.index)
            numeric = []
            for col in range(len(s)):
                for row in range(col,len(s)):
                    a = np.zeros_like(s)
                    a[row,col] = a[col,row] = 1e-6
                    b = quantities(s+a,model)
                    c = quantities(s-a,model)
                    numeric.append([(b[key]-c[key])/2e-6 for key in z.index])
            d = np.array(numeric).T
            np.testing.assert_allclose(z.se,np.sqrt(np.diag(d@v@d.T)),rtol=1e-6)
            if model=='education':
                self.assertAlmostEqual(z.at['coffee_tea_rg','estimate'],.48*.35)
                self.assertGreater(z.at['common_EA','estimate'],0)

    def test_posthoc_covariance(self):
        from contrast_audit import estimate, PAIRS, holm
        for name in TRAITS:
            s,v=example(name)
            a=estimate(s,v,name)
            b=inference(s,v,name).set_index('contrast')
            for c in ['estimate','se']:
                np.testing.assert_allclose(a.loc[b.index,c],b[c],rtol=1e-7,atol=1e-11)
        s,v=example('items')
        a=estimate(s,v,'items')
        def paired(m):
            r=m/np.sqrt(np.outer(m.diagonal(),m.diagonal()))
            u,w,t,h,_=np.eye(5)
            def cor(a,b):return (a@r@b)/np.sqrt((a@r@a)*(b@r@b))
            return np.array([cor(u-w,t-h)-cor(u+w,t+h),cor(w,h)-cor(u,t)])
        result=paired(s)
        grad=[]
        for j in range(5):
            for i in range(j,5):
                m=s.astype(complex)
                m[i,j]+=1j*1e-18
                m[j,i]=m[i,j]
                grad.append(paired(m).imag/1e-18)
        g=np.array(grad).T
        np.testing.assert_allclose(a.loc[PAIRS,'estimate'],result,rtol=1e-9)
        np.testing.assert_allclose(a.loc[PAIRS,'se'],np.sqrt(np.diag(g@v@g.T)),rtol=1e-7)
        np.testing.assert_allclose(holm([.02,.001,.015]),[.03,.003,.03],atol=1e-10)

    def test_invalid_matrices(self):
        s,v = example('component')
        self.assertEqual(inference(s,v*1000,'component').status.iloc[0],'insufficient_h2_precision')
        s[0,:] = s[1,:]
        s[:,0] = s[:,1]
        self.assertIn('singular',inference(s,v,'component').status.iloc[0])
        v[0,2] += .01
        with self.assertRaises(ValueError):
            inference(s,v,'component')

    def test_matrix_integration(self):
        with tempfile.TemporaryDirectory() as tmp:
            project = Path(tmp)
            sw = project/'main/sweet/edu'
            dest = project/'source'
            dest.mkdir()
            (sw/'tables').mkdir(parents=True)
            s,v = save_model(sw/'genetics/preparation_items','items')
            joint_tests(s,v).to_csv(sw/'tables/item_joint_contrasts.csv',index=False)
            self.assertEqual(genetic(sw,dest,'auto')['items'],'ok')
            with self.assertRaises(FileNotFoundError):
                genetic(sw,dest,'required')
            self.assertEqual(genetic(sw,dest,'off')['items'],'not_requested')
            s,v=save_model(sw/'genetics','education')
            r=inference(s,v,'education').set_index('contrast')
            r=r.loc[['coffee_EA','tea_EA','difference_in_EA_correlations']].copy()
            r['drink']=['coffee','tea','coffee_minus_tea']
            r.to_csv(sw/'genetics/target_rg.csv',index=False)
            s,v=save_model(sw/'genetics/education','component')
            r=inference(s,v,'component')
            r=r.loc[~r.contrast.str.startswith('common_')].copy()
            r[['drink','contrast']]=r.contrast.str.split('_',n=1,expand=True)
            r.to_csv(sw/'genetics/joint_rg.csv',index=False)
            self.assertEqual(genetic(sw,dest,'required')['component'],'ok')
            result=pd.read_csv(dest/'D33_joint_genetics.csv')
            self.assertEqual(sum(result.focus_test),3)
            self.assertEqual(result.p_holm_focus.count(),3)
            self.assertTrue((result.loc[result.focus_test,'p_holm_focus']>=result.loc[result.focus_test,'p']).all())
            r['estimate']+=.03
            r.to_csv(sw/'genetics/joint_rg.csv',index=False)
            with self.assertRaisesRegex(ValueError,'does not reproduce'):
                genetic(sw,dest,'required')

    def test_paired_covariance(self):
        with tempfile.TemporaryDirectory() as tmp:
            source = Path(tmp)
            for i,col in [(10,'contrast'),(14,'drink')]:
                pd.DataFrame({col:['coffee','tea','coffee_minus_tea'],'estimate':[.2,.1,.1],
                    'se':[.03,.04,.03],'p':[.2,.1,.01]}).to_csv(source/f'D{i}_test.csv',index=False)
            paired(source)
            r = pd.read_csv(source/'D34_paired_gwas.csv')
            np.testing.assert_allclose(r['mean'],.15)
            np.testing.assert_allclose(r['covariance'],.0008)
            np.testing.assert_allclose(r.se,np.sqrt(.0041/4))

    def test_dependency(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            plan = root/'plan.json'
            plan.write_text(json.dumps(dict(env=dict(FLT_RUN_ID='a',FLT_OUT=str(root)),jobs={'flt-complete':{}})))
            receipt = root/'submission.json'
            for jobid in ['321','stale']:
                receipt.write_text(json.dumps({'flt-complete':dict(job_id=jobid,status='submitted')}))
                if jobid.isdigit():
                    self.assertEqual(dependency(root,dict(plan=str(plan),run='a')),['-w','done(321)'])
                else:
                    with self.assertRaises(RuntimeError):
                        dependency(root,dict(plan=str(plan),run='a'))

    def test_exact_ratings(self):
        rng = np.random.default_rng(42)
        n = 520
        index = pd.Index([str(i) for i in range(n)],name='eid')
        d = pd.DataFrame(dict(edu=rng.choice(['high','middle','low'],n),
            age=rng.uniform(40,70,n),sex=rng.integers(0,2,n),
            center=rng.integers(0,5,n)),index=index)
        for u,s in DRINKS.values():
            d[u] = rng.integers(1,4,n)
            d[s] = rng.integers(4,8,n)
        cohort = prepare(d)
        w = pd.DataFrame(index=index)
        for i in range(3):
            w[f'p26002_i{i}'] = 2000
            for gate,sugar in [(100240,100370),(100390,100490)]:
                w[f'p{gate}_i{i}'] = 1
                w[f'p{sugar}_i{i}'] = rng.choice([555,1,2,300,np.nan],n)
        x,y,z = exact_from_frames(cohort,w)
        self.assertEqual((len(x),len(y),len(z)),(12,8,6))
        self.assertTrue(x.groupby(['drink','minimum_days']).participants.nunique().eq(1).all())
        self.assertTrue(y.shared_people.gt(0).all())
        self.assertFalse('eid' in x.columns)

if __name__=='__main__':
    unittest.main()
