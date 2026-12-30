"""Independent reconstruction of the 24 D33 rows and two post hoc paired comparisons.
Uses the archived genetic and sampling covariances, without rerunning the source GWAS.
"""
from pathlib import Path
from contextlib import nullcontext
from zipfile import ZipFile
from io import BytesIO
import json
import hashlib
import numpy as np
import pandas as pd
from scipy.stats import norm

ORDERS = {'education':['G738','G855','edu'],
          'component':['G738','G855','Cog','NonCog'],
          'items':['G741','G740','G858','G857','edu']}
PRIMARY = ['coffee_tea_rg','common_NonCog_minus_Cog','common_preference_minus_general_EA']
PAIRS = ['preference_minus_general_across_drinks','sweetened_minus_unsweetened_across_drinks']

def holm(p):
    p=np.array(p,dtype=float)
    if not np.isfinite(p).all() or np.any((p>1)|(p<0)):
        raise ValueError("Invalid P values")
    idx=p.argsort()
    return np.minimum(1,np.maximum.accumulate(p[idx]*np.arange(len(p),0,-1)))[idx.argsort()]

def stats(s, model):
    sd=np.sqrt(s.diagonal())
    r=s/np.outer(sd,sd)
    d={}
    if model in ('education','component'):
        a,b=-r[0],-r[1]  # release is with minus without, orient toward without
        c=r[0,1]
        pooled=(a+b)/np.sqrt(2+2*c)
        if model=='education':
            d=dict(coffee_EA=a[2],tea_EA=b[2],coffee_tea_rg=c,
                   common_EA=pooled[2],difference_in_EA_correlations=a[2]-b[2])
        else:
            for lab,w in [('coffee',a),('tea',b),('common',pooled)]:
                d[lab+'_Cog']=w[2]
                d[lab+'_NonCog']=w[3]
                d[lab+'_NonCog_minus_Cog']=w[3]-w[2]
    elif model=='items':
        cross={}
        for sig,kind in [(-1,'preference'),(1,'general_liking')]:
            # Each rating is genetically standardised. Standardise each drink score
            # before combining drinks. Re-estimate both denominators at every step.
            dc=np.sqrt(2+2*sig*r[0,1])
            dt=np.sqrt(2+2*sig*r[2,3])
            coffee=(r[0,4]+sig*r[1,4])/dc
            tea=(r[2,4]+sig*r[3,4])/dt
            cross[sig]=(r[0,2]+r[1,3]+sig*(r[1,2]+r[0,3]))/(dc*dt)
            combined=(coffee+tea)/np.sqrt(2+2*cross[sig])
            for lab,x in [('coffee',coffee),('tea',tea),('common',combined)]:
                d[lab+'_'+kind+'_EA']=x
        for lab in ['coffee','tea','common']:
            d[lab+'_preference_minus_general_EA']=d[lab+'_preference_EA']-d[lab+'_general_liking_EA']
        d['cross_drink_item_preference_rg']=cross[-1]
        # Additional, post hoc descriptive estimates and two paired difference tests
        d['cross_drink_item_general_rg']=cross[1]
        d[PAIRS[0]]=cross[-1]-cross[1]
        d['cross_drink_sweetened_rg']=r[1,3]
        d['cross_drink_unsweetened_rg']=r[0,2]
        d[PAIRS[1]]=r[1,3]-r[0,2]
    else:
        raise ValueError(model)
    return d

def check_matrix(m,k):
    if m.shape!=(k,k) or not np.isfinite(m).all() or not np.allclose(m,m.T,rtol=1e-9,atol=1e-14):
        raise ValueError('Malformed covariance matrix')
    ev=np.linalg.eigvalsh(m)
    if ev.min() < -1e-8*max(1e-30,abs(ev).max()):
        raise ValueError('Indefinite covariance matrix')

def estimate(s,v,model):
    k=len(s)
    vech=[(i,j) for j in range(k) for i in range(j,k)]
    check_matrix(s,k)
    check_matrix(v,len(vech))
    if (np.diag(s)<=0).any() or np.linalg.eigvalsh(s/np.sqrt(np.outer(s.diagonal(),s.diagonal()))).min()<1e-6:
        raise ValueError('Invalid genetic variances or nearly singular matrix')
    if any(s[i,i]<4*np.sqrt(v[h,h]) for h,(i,j) in enumerate(vech) if i==j):
        raise ValueError('Low heritability precision')
    q=stats(s,model)
    def y(mat):return np.array(list(stats(mat,model).values()))
    # Five-point symmetric finite differences, independent of the original complex step.
    def jac(size):
        g=[]
        for i,j in vech:
            h=size*np.sqrt(s[i,i]*s[j,j])
            dx=np.zeros_like(s)
            dx[i,j]=dx[j,i]=h
            g.append((y(s-2*dx)-8*y(s-dx)+8*y(s+dx)-y(s+2*dx))/(12*h))
        return np.array(g).T
    g=jac(1e-4)
    np.testing.assert_allclose(g,jac(5e-5),rtol=2e-7,atol=5e-9)
    se=np.sqrt((g@v@g.T).diagonal())
    if not (np.isfinite(se)&(se>0)).all():
        raise ValueError('Non-positive or missing SE')
    e=np.array(list(q.values()))
    return pd.DataFrame(dict(model=model,contrast=list(q),estimate=e,se=se,lower=e-1.96*se,
                             upper=e+1.96*se,p=2*norm.sf(np.abs(e/se)))).set_index('contrast')

def csv(z,name,**kw):
    return pd.read_csv(BytesIO(z.read(name)),float_precision='round_trip',**kw)

class FreshTables:
    """Read only files named by this module in the current publication staging area."""
    def __init__(self,folder):
        self.folder=folder
    def read(self,name):
        return (self.folder/name).read_bytes()

def analyse(source,out,book=None):
    source=Path(source)
    out=Path(out)
    out.mkdir(parents=True,exist_ok=True)
    fresh=source.is_dir()
    reader=nullcontext(FreshTables(source)) if fresh else ZipFile(source)
    with reader as z:
        if not fresh and len(z.namelist())!=len(set(z.namelist())):raise ValueError('Duplicate entries')
        status=json.loads(z.read('status.json'))
        if status['joint']!={m:'ok' for m in ORDERS} or status['gwas_adjustments']!=[] or status['mvmr_used'] is not False:
            raise ValueError('This review expects the three marginal joint models and no additional GWAS adjustment')
        ref=csv(z,'D33_joint_genetics.csv').set_index('contrast')
        if len(ref)!=24 or not ref.index.is_unique or not ref.status.eq('ok').all() or set(ref.index[ref.focus_test])!=set(PRIMARY):
            raise ValueError('Unexpected D33 table')
        rows=[]
        for m,order in ORDERS.items():
            prefix='Covariance/'+m+'/'
            s=csv(z,prefix+'S.csv',index_col=0)
            if list(s.index)!=order or list(s.columns)!=order:raise ValueError('Check trait order')
            v=csv(z,prefix+'V.csv',header=None)
            rows.append(estimate(s.to_numpy(),v.to_numpy(),m))
        allrows=pd.concat(rows)
        if not allrows.index.is_unique:raise ValueError('Repeated contrasts')
        current=allrows.loc[ref.index].copy()
        current['p_holm_all']=holm(current.p)
        current.loc[PRIMARY,'p_holm_focus']=holm(current.loc[PRIMARY,'p'])
        if not ref.model.equals(current.model):raise ValueError('Model mismatch')
        for k in ['estimate','se','lower','upper','p','p_holm_focus','p_holm_all']:
            np.testing.assert_allclose(current[k],ref[k],rtol=2e-7 if k.startswith('p') else 1e-8,atol=1e-300 if k.startswith('p') else 1e-11,equal_nan=True)
        if book:
            tab=pd.read_excel(book,sheet_name='D33 Joint genetic tests',engine='openpyxl').set_index('contrast')
            if not tab.index.is_unique or set(tab.index)!=set(ref.index):raise ValueError('Workbook table mismatch')
            tab=tab.loc[ref.index]
            for k in ['estimate','se','lower','upper','p','p_holm_focus','p_holm_all']:
                np.testing.assert_allclose(tab[k],ref[k],rtol=1e-11,atol=0,equal_nan=True)
            for k in ['model','focus_test','status']:
                if not tab[k].equals(ref[k]):raise ValueError('Workbook metadata mismatch')
        if not fresh:current.to_csv(out/'D33_recalculated.csv',float_format='%.16g')
        extra=allrows.loc[['cross_drink_item_preference_rg','cross_drink_item_general_rg',PAIRS[0],
                           'cross_drink_sweetened_rg','cross_drink_unsweetened_rg',PAIRS[1]]].copy()
        extra['role']=['D33 context','descriptive','post hoc test','descriptive','descriptive','post hoc test']
        # Only test the paired differences for the extension. Do not test the
        # contextual correlations against zero. No false P = 0 from underflow.
        extra.loc[~extra.index.isin(PAIRS),'p']=np.nan
        extra.loc[PAIRS,'p_holm_2']=holm(extra.loc[PAIRS,'p'])
        extra.loc[PAIRS,'p_holm_26']=holm(list(current.p)+list(extra.loc[PAIRS,'p']))[-2:]
        extra.to_csv(out/'D35_cross_drink_exploratory.csv',float_format='%.16g')
        screen=csv(z,'D01_screen.csv')
        n=csv(z,'D12_sample_sizes.csv').set_index('id')
        ea=screen.query("outcome=='edu'").set_index('food')
        if not ea.index.is_unique or ea.loc[['G738','G855','G740','G741','G857','G858']].rg.isna().any():raise ValueError('Check D01')
        ids=['G740','G741','G857','G858']
        beverage=ea.loc[ids,['food_label','rg','rg_se']].copy()
        beverage['lower']=beverage.rg-1.96*beverage.rg_se
        beverage['upper']=beverage.rg+1.96*beverage.rg_se
        if not fresh:beverage.to_csv(out/'D01_beverages.csv',float_format='%.16g')
        # Check the orientation of the original released preference GWAS.
        for food,contrast in [('G738','coffee_EA'),('G855','tea_EA')]:
            if ea.loc[food,'rg']*current.loc[contrast,'estimate']<0 and abs(ea.loc[food,'rg'])>4*ea.loc[food,'rg_se'] and abs(current.loc[contrast,'estimate'])>4*current.loc[contrast,'se']:
                raise ValueError('Check contrast orientation in '+food)
        groups=csv(z,'D06_liking_choice_groups.csv')
        wanted={(a,b,c) for a in ('coffee','tea') for b in ('sweetened','unsweetened') for c in (0,1)}
        fields=['drink','preference','degree','status','drinkers','drinkers_with_documented_sugar']
        sugar='unavailable'
        if set(fields).issubset(groups.columns):
            groups=groups[groups.status.eq('ok')&groups.preference.isin(['sweetened','unsweetened'])]
            keys=list(groups[['drink','preference','degree']].itertuples(index=False,name=None))
            if len(set(keys))!=len(keys):raise ValueError('Repeated D06 cells')
            if set(keys)==wanted and not groups[fields].isna().any().any():
                n1=groups.drinkers
                n2=groups.drinkers_with_documented_sugar
                if ((n1<=0)|(n2<0)|(n2>n1)|(n1%1!=0)|(n2%1!=0)).any():
                    raise ValueError('Invalid D06 counts')
                observed=groups.groupby(['drink','preference'])[['drinkers','drinkers_with_documented_sugar']].sum()
                observed['documented_pct_lower_bound']=100*observed.drinkers_with_documented_sugar/observed.drinkers
                observed.to_csv(out/'D36_documented_sugar.csv',float_format='%.10g')
                sugar='ok'
        report={'source_sha256':None if fresh else hashlib.sha256(source.read_bytes()).hexdigest(),
                'D33_sha256':hashlib.sha256(z.read('D33_joint_genetics.csv')).hexdigest(),'status':status,
                'D33_rows_verified':len(current),'D33_workbook_verified':bool(book),
                'largest_absolute_difference':{k:float((current[k]-ref[k]).abs().max()) for k in ['estimate','se','lower','upper']},
                'largest_relative_P_difference':float(((current.p[ref.p>0]/ref.p[ref.p>0])-1).abs().max()) if (ref.p>0).any() else None,
                'D36':sugar,'additional_paired_comparisons':PAIRS}
        (out/'D33_verification.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf8')
        print('D33 verified against S and V. Rows:',len(current))
        print(extra.loc[PAIRS,['estimate','lower','upper','p','p_holm_2','p_holm_26']].to_string())
        return current,extra,beverage,n,len(ea)
