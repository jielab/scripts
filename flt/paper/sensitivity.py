"""Additional exploratory sensitivity options for publication, keeping the analysis run immutable."""
import os,subprocess,sys,tempfile
from pathlib import Path
import pandas as pd
import numpy as np
from scipy.stats import norm
HERE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(HERE/'sweet'))

def fit(g, y, mode):
    """Frisch-Waugh-Lovell estimate and person-level HC1 influences, never persisted."""
    from scipy.stats import t
    cats=pd.get_dummies(g[['sex','center']].astype('string'),drop_first=True,dtype=float)
    controls=pd.concat([g[['age']],cats],axis=1)
    if mode!='baseline':
        scores = pd.get_dummies(g[mode],drop_first=True,dtype=float)
        controls = pd.concat([controls,scores],axis=1)
    Z = np.column_stack((np.ones(len(g)),controls.to_numpy(float)))
    X = np.column_stack((g.degree.to_numpy(float),g[y].to_numpy(float)*100))
    coef,_,rank,_ = np.linalg.lstsq(Z,X,rcond=None)
    e,v = (X-Z@coef).T
    den = e@e
    df = len(g)-rank-1
    if den<1e-10 or df<2:
        raise ValueError('Degree comparison not identified')
    b = e@v/den
    influence = pd.Series(e*(v-b*e)/den*np.sqrt(len(g)/df),index=g.index)
    se = np.linalg.norm(influence)
    if not np.isfinite(se) or se<=0:
        raise ValueError('Invalid uncertainty for '+y)
    q = t.ppf(.975,df)
    return dict(participants=len(g),degree_n=int(g.degree.sum()),no_degree_n=int(len(g)-g.degree.sum()),
                difference_pp=b,se_pp=se,lower_pp=b-q*se,upper_pp=b+q*se,p=2*t.sf(abs(b/se),df)),influence

def joint_test(a,b,w1,w2):
    v=a[0]['difference_pp']*w1+b[0]['difference_pp']*w2
    x,y=a[1].align(b[1],fill_value=0.)
    se=np.linalg.norm(x*w1+y*w2)
    common=len(a[1].index.intersection(b[1].index))
    if not np.isfinite(se) or se<=0:
        return dict(shared_people=common,difference_pp=v,status='no_sampling_variation')
    return dict(shared_people=common,difference_pp=v,se_pp=se,lower_pp=v-1.96*se,
                upper_pp=v+1.96*se,p=2*norm.sf(abs(v/se)),status='ok')

def exact_from_frames(cohort,w):
    from liking_choice import recall_rows
    from models import DRINKS
    from bounds import holm
    data,record,paired,tests = [],[],{},[]
    for drink,(u,s) in DRINKS.items():
        recall,audit=recall_rows(w,drink)
        if recall.empty:
            raise ValueError('No confirmed drinking days for '+drink)
        sums=recall.groupby(level=0).sum()
        sums['days']=recall.groupby(level=0).size()
        d=cohort.join(sums,how='inner')
        d=d[d[drink].lt(0)&d.degree.notna()].copy()
        d['dose_fraction']=d.high/d.quantified.replace(0,np.nan)
        d['score']=d[drink]
        d['both_ratings']=10*d[u]+d[s]
        d['any_quantified']=d.quantified.gt(0).astype(float)
        d['documented_high_share']=d.high/d.days
        d['quantified_share']=d.quantified/d.days
        h=d.dropna(subset=['degree','age','sex','center','both_ratings'])
        def supported(a):
            return a[a.groupby('both_ratings').degree.transform('nunique').eq(2)]
        all_confirmed=supported(h)
        for metric in ['any_quantified','quantified_share','documented_high_share']:
            # These endpoints measure reporting only. No inference of zero intake on blanks.
            if all_confirmed[metric].nunique()<2:
                record.append(dict(drink=drink,metric=metric,status='constant'))
            else:
                rec,_=fit(all_confirmed,metric,'both_ratings')
                record.append(dict(drink=drink,metric=metric,status='ok',**rec))
        for days in [1,2]:
            eligible=h[h.quantified.ge(days)]
            g=supported(eligible)
            common=dict(drink=drink,minimum_days=days,original_n=len(eligible),
                        excluded_no_common_support=len(eligible)-len(g),
                        rating_pairs=g.both_ratings.nunique())
            estimates={}
            for mode in ['baseline','score','both_ratings']:
                estimates[mode]=fit(g,'dose_fraction',mode)
                data.append(dict(**common,adjustment=mode,**estimates[mode][0]))
            paired[drink,days]=estimates['both_ratings']
            tests.append(dict(contrast=drink+'_exact_minus_gap',minimum_days=days,
                        **joint_test(estimates['both_ratings'],estimates['score'],1,-1)))
    for days in [1,2]:
        a,b=paired['coffee',days],paired['tea',days]
        for name,u,v in [('equal_weight_mean',.5,.5),('coffee_minus_tea',1,-1)]:
            tests.append(dict(contrast=name,minimum_days=days,**joint_test(a,b,u,v)))
    result=pd.DataFrame(data)
    result['p_holm_two_drinks']=np.nan
    for days in (1,2):
        ix=(result.minimum_days==days)&(result.adjustment=='both_ratings')
        result.loc[ix,'p_holm_two_drinks']=holm(result.loc[ix,'p'].values)
    return result,pd.DataFrame(tests),pd.DataFrame(record)

def exact(project,dest,option):
    if option=='off':
        return 'not_requested'
    from models import prepare,load_table
    from liking_choice import read_webq
    path=project/'tmp/cohort/fpq-cross-section.rds'
    ygb=Path(os.getenv('FLT_YGB',os.getenv('DIR_YGB','/work/sph-huangj/phe/ygb')))
    raw=Path(os.getenv('SWEET_WEBQ_CHOICE_TSV',str(ygb/'rap/diet.tab.gz')))
    if not path.is_file() or not raw.is_file():
        if option=='required':
            raise FileNotFoundError('Exact ratings require '+str(path)+' and '+str(raw))
        return 'unavailable_missing_input'
    # TemporaryDirectory is private. No individual values, IDs or influences are exported.
    with tempfile.TemporaryDirectory(dir=project/'tmp',prefix='flt-rating-') as td:
        part=Path(td)/'cohort.tsv'
        subprocess.run(['bash',str(HERE/'f/r_runtime.sh'),'--vanilla',str(HERE/'paper/ratings.R'),str(path),str(part)],check=True)
        frame=prepare(load_table(part))
        w=read_webq(raw,frame.index)
        tables=exact_from_frames(frame,w)
        for name,result in zip(['D29_exact_ratings','D31_joint_tests','D32_recording_checks'],tables):
            result.to_csv(dest/(name+'.csv'),index=False)
    return 'complete'
