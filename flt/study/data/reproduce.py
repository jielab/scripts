"""Execute in any directory. Original data are read-only. Requires numpy, scipy, pandas."""
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import norm
import contrast_core as core
import os
root=Path(os.environ['FLT_RENDER_INPUT'])
inp=root/'input'
out=root/'derived'
out.mkdir(exist_ok=True)
read=lambda x:pd.read_csv(inp/(x+'.csv'))
# Original 24-test family and the two subsequent comparisons
res=[]
for model,ids in core.ORDERS.items():
    s=read('Covariance/'+model+'/S').set_index('Unnamed: 0')
    assert list(s)==ids==list(s.index)
    v=pd.read_csv(inp/'Covariance'/model/'V.csv',header=None)
    res.append(core.estimate(s.values,v.values,model))
joint=pd.concat(res)
z=read('D33').set_index('contrast')
for k in ['estimate','se','lower','upper']:
    np.testing.assert_allclose(z[k],joint.loc[z.index,k],rtol=2e-7,atol=1e-9)
np.testing.assert_allclose(core.holm(z.p),z.p_holm_all,rtol=1e-7)
more=read('D35').set_index('contrast')
np.testing.assert_allclose(more[['estimate','se']],joint.loc[more.index,['estimate','se']],atol=1e-9)
# Standardise at every evaluation, using the same column-major lower triangle for V.
def six(S,model):
    R=S/np.sqrt(np.outer(S.diagonal(),S.diagonal()))
    u,w,t,b,g,n=np.eye(6)
    std=lambda a:a/np.sqrt(a@R@a)
    p=std(std(u-w)+std(t-b))
    l=std(std(u+w)+std(t+b))
    d={k:R[j,5]-R[j,4] for j,k in enumerate(ids[:4])}
    d['coffee_asymmetry']=d['G741']+d['G740']
    d['tea_asymmetry']=d['G858']+d['G857']
    d['preference']=p@R@(n-g)
    d['overall']=l@R@(n-g)
    d['specificity']=d['preference']-d['overall']
    d['asymmetry_tea_minus_coffee']=d['tea_asymmetry']-d['coffee_asymmetry']
    for name,x in [('pref',p),('mean',l),*zip(ids[:4],[u,w,t,b])]:
        for tag,y in [('Cog',g),('NonCog',n)]:
            d[name+'_'+tag]=x@R@y
    return d
ids=['G741','G740','G858','G857','Cog','NonCog']
s=read('six_S').set_index('Unnamed: 0')
assert list(s)==ids==list(s.index)
v=pd.read_csv(inp/'six_V.csv',header=None)
core.stats=six
sixfit=core.estimate(s.values,v.values,'six')
a=read('six_tests').set_index('contrast').rename(columns={'p_holm':'p_holm_10'})
np.testing.assert_allclose(a[['estimate','se']],sixfit.loc[a.index,['estimate','se']],atol=1e-9)
sixfit['holm10']=pd.Series(core.holm(sixfit.iloc[:10].p),index=sixfit.index[:10])
np.testing.assert_allclose(a.p_holm_10,core.holm(a.p),atol=1e-9)
sixfit.to_csv(out/'six_estimates.csv')
pool=pd.concat([joint.loc[z.index],joint.loc[core.PAIRS],sixfit.iloc[:10]])
assert len(pool)==36
pool['holm36']=core.holm(pool.p)
pool.to_csv(out/'genetic_36.csv')
joint.to_csv(out/'joint.csv')
# Recompute behavioural contrasts from matched regression slopes.
bh=read('behaviour')
task=[]
for (bev,x),f in bh[bh.exposure.isin(['completion','effort'])].groupby([bh.outcome.str.split('_').str[0],'exposure']):
    key=f.set_index(['model','outcome'])
    u=key.loc['rating_points',bev+'_without']
    w=key.loc['rating_points',bev+'_with']
    p=key.loc['common_sample',bev]
    m=key.loc['general_liking',bev+'_mean']
    assert u.n==w.n==p.n==m.n
    sdp=(u.beta-w.beta)/p.beta
    sdm=(u.beta+w.beta)/(2*m.beta)
    cov=(u.se**2-w.se**2)/(2*sdp*sdm)
    diff=p.beta-m.beta
    se=np.sqrt(p.se**2+m.se**2-2*cov)
    task.append([bev,x,p.n,p.beta,p.se,m.beta,m.se,cov,diff,se,2*norm.sf(abs(diff/se))])
task=pd.DataFrame(task,columns='drink predictor n pref se_pref mean se_mean cov difference se p'.split())
task['holm4']=core.holm(task.p)
task.to_csv(out/'task_slopes.csv',index=False)
# Added descriptive analysis. Each cell is a participant count, independent within a drink.
# The same person may contribute to both drinks. No between-drink test is made.
rng=np.random.default_rng(20261228)
rec=read('D06')
summary=[]; rates=[]; inter=[]; day=[]
def parts(x):
    # x dims: replicate, degree (0,1), preference (S,tie,U), report (yes,no)
    n=x.sum(-1)
    w=n/n.sum(-1,keepdims=True)
    p=x[...,0]/n
    total=(w*p).sum(-1)
    mix=(np.diff(w,axis=1)[:,0]*p.mean(1)).sum(-1)
    within=(np.diff(p,axis=1)[:,0]*w.mean(1)).sum(-1)
    gap=total[:,1]-total[:,0]
    np.testing.assert_allclose(mix+within,gap,atol=1e-12)
    return 100*np.column_stack([total,gap,mix,within,mix/gap])
for bev,f in rec.groupby('drink'):
    names=['sweetened','tie','unsweetened']
    mat=lambda k:f.pivot(index='degree',columns='preference',values=k).loc[[0,1],names].values
    n=mat('drinkers'); y=mat('drinkers_with_documented_sugar')
    assert (n.sum(0)==read('F3_recall_counts').query('drink==@bev').set_index('preference').loc[names,'drinkers'].values).all()
    x=np.stack([y,n-y],axis=-1)
    boot=np.stack([rng.multinomial(int(row.sum()),row.ravel()/row.sum(),size=50000) for row in x],axis=1).reshape(-1,2,3,2)
    point=parts(x[None])[0]
    lo,hi=np.quantile(parts(boot),[.025,.975],axis=0)
    for j,label in enumerate(['no_degree','degree','gap','composition','within','composition_share']):
        summary.append([bev,label,point[j],lo[j],hi[j]])
    p=y/n
    d=(p[1]-p[0])*100
    v=(p*(1-p)/n).sum(0)*10000
    for j,k in enumerate(names):
        rates.append([bev,k,n[0,j],y[0,j],100*p[0,j],n[1,j],y[1,j],100*p[1,j],d[j],d[j]-1.96*np.sqrt(v[j]),d[j]+1.96*np.sqrt(v[j])])
    b=d[2]-d[0];se=np.sqrt(v[0]+v[2])
    inter.append([bev,b,se,b-1.96*se,b+1.96*se,2*norm.sf(abs(b/se))])
    a=parts(np.stack([mat('positive_sugar_days'),mat('drinking_days')-mat('positive_sugar_days')],axis=-1)[None])[0]
    day.append([bev,*a])
for name,rows,cols in [('decomposition',summary,'drink term estimate lower upper'),
                      ('sugar_strata',rates,'drink preference n0 yes0 pct0 n1 yes1 pct1 difference lower upper'),
                      ('interaction',inter,'drink difference se lower upper p'),
                      ('day_sensitivity',day,'drink no_degree degree gap composition within composition_share')]:
    df=pd.DataFrame(rows,columns=cols.split())
    if name=='interaction':df['holm2']=core.holm(df.p)
    df.to_csv(out/(name+'.csv'),index=False)
    print(df.round(6).to_string(index=False))
print(pool.loc[['common_NonCog_minus_Cog','preference','specificity']])
# Audit multiplicity and the recorded-use table independently of the paper.
from scipy.stats import false_discovery_control
screen=read('D01')
assert len(screen)==182*screen.outcome.nunique() and screen.food.nunique()==182
for outcome,group in screen.groupby('outcome'):
    assert len(group)==182
    np.testing.assert_allclose(false_discovery_control(group.rg_p),group.rg_q,atol=1e-13)
counts=rec.groupby(['drink','preference'])[['drinkers','drinkers_with_documented_sugar']].sum()
pd.testing.assert_frame_equal(counts,read('F3_recall_counts').set_index(['drink','preference'])[counts.columns].sort_index(),check_dtype=False)
assert (rec.positive_sugar_days+rec.unclassified_sugar_days==rec.drinking_days).all()
np.testing.assert_allclose(core.holm(bh[bh.family=='follow_through_4'].p),bh[bh.family=='follow_through_4'].p_holm,atol=1e-12)
vs=read('variants')
assert len(vs)>0 and not vs.duplicated(['exposure','outcome']).any()
assert vs.p_holm.dropna().between(0,1).all()
print('Verified screen, documented sugar counts, task tests and selected-variant multiplicity.')
