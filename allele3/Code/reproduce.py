"""Recompute article contrasts from released summary tables only.
python reproduce.py [Source_Data] [destination]. See README for dependencies.
"""
import numpy as np, pandas as pd, sys
if not __debug__:
    raise RuntimeError("Use standard Python without -O to run all validation checks.")
from pathlib import Path
from scipy.stats import t
root=Path(__file__).resolve().parents[1]
src=Path(sys.argv[1]) if len(sys.argv)>1 else root/'Source_Data'
dest=Path(sys.argv[2]) if len(sys.argv)>2 else root/'Derived'
dest.mkdir(exist_ok=True,parents=True)
def read(k):return pd.read_csv(src/(k+'.csv'))
def save(x,k):
 d=pd.DataFrame(x);d.to_csv(dest/(k+'.csv'),index=False,float_format='%.12g');return d
ch=['chr'+str(i) for i in range(1,23)]
def vec(x):
 a=x.reindex(ch).to_numpy();assert np.isfinite(a).all()
 return np.r_[a.sum(),a.sum()-a]
def ci(x):
 assert len(x)==23
 se=np.sqrt(21)*np.std(x[1:])
 q=t.ppf(.975,21)*se
 return dict(value=x[0],lo=x[0]-q,hi=x[0]+q,se=se,omit6=x[6],min_del=x[1:].min(),max_del=x[1:].max())
b=read('ModernBlocks')
assert len(b)==396 and not b.duplicated(['chrom','peer','cut','estimate']).any()
np.testing.assert_allclose(b.merged+b.within,b.total,atol=2e-8)
m=read('Modern')
groups=['AFR','EAS'];studies=['gnomAD','All_of_Us','cross'];cuts=[.01,.02,.05]
cols=['merged','within','total','n']
res=[];ang=[];con=[];z={};v={};per=[]
for group in groups:
 for h,cut in enumerate(cuts):
  for subset in ['cumulative','band']:
   for study in studies:
    d=b.query("peer==@group and estimate==@study").set_index('chrom')
    w=d[d.cut==cut][cols].loc[ch]
    if subset=='band' and h<2:w=w-d[d.cut==cuts[h+1]][cols].loc[ch]
    assert (w.n>0).all()
    name=(group,cut,subset,study)
    v[name]={k:vec(w[k]) for k in cols}
    B,T,N=[v[name][k] for k in ('within','total','n')]
    z[name]=100*B/T
    r=dict(peer=group,cut=cut,subset=subset,study=study,n=int(N[0]),**ci(z[name]),A_per_site=(T[0]-B[0])/N[0],B_per_site=B[0]/N[0],T_per_site=T[0]/N[0])
    res.append(r)
    if subset=='cumulative':
     r0=m.query('peer==@group and cut==@cut and estimate==@study').iloc[0]
     np.testing.assert_allclose([N[0],T[0],*list(ci(z[name]).values())[:3]],[r0.n,r0.total,r0.within_pct,r0.lo,r0.hi],atol=1e-7,rtol=1e-8)
    if study=='cross':
     for i,c in enumerate(ch):per.append(dict(peer=group,cut=cut,subset=subset,chrom=c,share=100*w.loc[c,'within']/w.loc[c,'total'],n=int(w.loc[c,'n']),delete=z[name][i+1]))
   for k in cols[:3]:
    g,a,c=[v[group,cut,subset,l][k] for l in studies]
    sim=c/np.sqrt(g*a);assert (abs(sim)<=1+1e-9).all()
    ang.append(dict(peer=group,cut=cut,subset=subset,metric=k,**ci(sim)))
def add(label,pop,study,x):
 con.append(dict(contrast=label,group=pop,study=study,**ci(x)))
for s in studies:
 for subset in ['band','cumulative']:
  for group in groups:
   add(subset+'_5minus1',group,s,z[group,.05,subset,s]-z[group,.01,subset,s])
  dif=[]
  for cut in cuts:
   delta=z['EAS',cut,subset,s]-z['AFR',cut,subset,s]
   dif.append(delta);add(subset+'_EASminusAFR',cut,s,delta)
  add(subset+'_difference_of_differences','high-low',s,dif[-1]-dif[0])
for g in groups:
 for c in cuts:
  add('gnomAD_minus_All_of_Us',g+'_'+str(c),'paired',z[g,c,'cumulative','gnomAD']-z[g,c,'cumulative','All_of_Us'])
save(res,'ModernFrequency');save(con,'PairedContrasts');save(ang,'CatalogueCosines');per=save(per,'Chromosomes')
for g in groups:
 for s in ['cumulative','band']:
  x=per.query('peer==@g and subset==@s').pivot(index='chrom',columns='cut',values='share')
  print(g,s,'higher on', (x[.05]>x[.01]).sum(), 'of 22 chromosomes')
q=read('Partition')
p=q.middle_ALT1_pct/100;y=q.middle_ALT2_pct/100;u=p+y
A=(q.v1+q.v2+2*q.cov_adj)/(u*(1-u));B=(y*y*q.v1+p*p*q.v2-2*p*y*q.cov_adj)/(p*y*u)
np.testing.assert_allclose(np.stack([A,B,A+B]),q[['merged','within','total']].values.T,rtol=2e-7,atol=1e-6)
a=[];hist={}
for j,c in enumerate(cuts):
 for subset in ['cumulative','band']:
  least=np.minimum(np.minimum(p,y),1-u)
  take=(least>c)
  if subset=='band' and j<2:take &= least<=cuts[j+1]
  d=q[take].groupby('chrom')[['within','total']].sum()
  val=100*vec(d.within)/vec(d.total)
  hist[c,subset]=val
  a.append(dict(subset=subset,cut=c,n=int(take.sum()),**ci(val)))
for subset in ['cumulative','band']:
 a.append(dict(subset=subset,cut='5minus1',n=None,**ci(hist[.05,subset]-hist[.01,subset])))
save(a,'AncientFrequency')
# Symmetric two-way decomposition with total cross-products as band weights.
decomp=[];weights={};share={}
for g in groups:
 weights[g]=np.array([v[g,c,'band','cross']['total']/v[g,.01,'cumulative','cross']['total'] for c in cuts])
 share[g]=np.array([z[g,c,'band','cross'] for c in cuts])
 assert np.allclose(weights[g].sum(0),1)
 for j,c in enumerate(cuts):decomp.append(dict(term=g+'_weight_'+str(c),**ci(100*weights[g][j])))
wa,we=weights['AFR'],weights['EAS']
sa,se=share['AFR'],share['EAS']
mix=((we-wa)*(se+sa)/2).sum(0)
cond=((se-sa)*(we+wa)/2).sum(0)
np.testing.assert_allclose(mix+cond,z['EAS',.01,'cumulative','cross']-z['AFR',.01,'cumulative','cross'])
for k,a0 in [('band_weights',mix),('within_bands',cond),('overall',mix+cond),('common_weights_AFR',(sa*(wa+we)/2).sum(0)),('common_weights_EAS',(se*(wa+we)/2).sum(0))]:
 decomp.append(dict(term=k,**ci(a0)))
save(decomp,'BandDecomposition')
# The middle-frequency paired panel also supports metrics without frequency weighting.
alt=[]
r=q.copy()
r['minimum']=np.minimum(np.minimum(p,y),1-u)
r['sum_square']=r.v1+r.v2+2*r.cov_adj
r['gap_square']=r.v1+r.v2-2*r.cov_adj
r['sum_raw']=(r.d1+r.d2)**2
r['gap_raw']=(r.d1-r.d2)**2
r['raw_A']=r.sum_raw/(u*(1-u));r['raw_B']=(y*r.d1-p*r.d2)**2/(p*y*u)
r['n']=1
r['alt2_var']=r.v2
r['both_var']=r.v1+r.v2
for measure,f1,f2 in [('raw_geometry','raw_B','raw_A'),('gap_corrected','gap_square','sum_square'),('gap_raw','gap_raw','sum_raw'),('ALT2_variation','alt2_var','v1')]:
 hh=[]
 for j,c in enumerate(cuts):
  sub=r[(r.minimum>c)&(r.minimum<=(cuts[j+1] if j<2 else 1))]
  xx=sub.groupby('chrom')[[f1,f2]].sum()
  h0=100*vec(xx[f1])/vec(xx[f1]+xx[f2])
  hh.append(h0)
  alt.append(dict(measure=measure,cut=c,n=len(sub),**ci(h0)))
 alt.append(dict(measure=measure,cut='5minus1',n=None,**ci(hh[-1]-hh[0])))
save(alt,'AncientMetrics')
# Subset sensitivity and chromosome-level checks. 'Same order' uses a strict lead in all periods.
r0=read('RankSites').merge(r[['chrom','pos','ref','ALT1','ALT2','minimum']],on=['chrom','pos','ref','ALT1','ALT2'],validate='one_to_one')
rr=[]
for status,sub in [('same_order',r0[r0.observed_order!='Order varies']),('non_screen',r0[~r0.screen]),('clear_ALT1',r0[r0[['early_gap_pp','middle_gap_pp','recent_gap_pp']].max(axis=1)<-5])]:
 f=[]
 for j,c in enumerate(cuts):
  yy=sub[(sub.minimum>c)&(sub.minimum<=(cuts[j+1] if j<2 else 1))]
  xx=yy.groupby('chrom')[['within','total']].sum()
  zz=100*vec(xx.within)/vec(xx.total)
  f.append(zz)
  rr.append(dict(group=status,cut=c,n=len(yy),**ci(zz)))
 rr.append(dict(group=status,cut='5minus1',n=None,**ci(f[-1]-f[0])))
save(rr,'AncientSubsets')
changes=[]
for g in groups:
 piv=per.query('peer==@g and subset=="band"').pivot(index='chrom',columns='cut',values='share').reindex(ch)
 for chrom,row in piv.iterrows():
  changes.append(dict(peer=g,chrom=chrom,low=row[.01],medium=row[.02],high=row[.05],difference=row[.05]-row[.01],monotone=row[.05]>row[.02]>row[.01]))
save(changes,'ChromosomeDifferences')
decs=[]
for study in studies:
 xx={};yy={}
 for g in groups:
  xx[g]=np.array([v[g,c,'band',study]['total']/v[g,.01,'cumulative',study]['total'] for c in cuts])
  yy[g]=np.array([z[g,c,'band',study] for c in cuts])
 wx=(xx['AFR']+xx['EAS'])/2
 for name,value in [('observed',z['EAS',.01,'cumulative',study]-z['AFR',.01,'cumulative',study]),('weight_component',((xx['EAS']-xx['AFR'])*(yy['EAS']+yy['AFR'])/2).sum(0)),('common_weights',((yy['EAS']-yy['AFR'])*wx).sum(0))]:
  decs.append(dict(study=study,term=name,**ci(value)))
save(decs,'CatalogueDecompositions')


# Ancillary numerical checks for the dated panels and preselected examples.
leads=read('Reich_Leads')
windows=read('Reich_Windows')
assert len(windows)==479*9 and windows.local_pct.isna().sum()==29*9
windows=windows[windows.panel_id.isin(leads.loc[leads.match=='measured','panel_id'])].copy()
assert len(leads)==479 and leads.absX_agrees.sum()==452
assert len(windows)==4050 and windows.panel_id.nunique()==450
assert (windows.groupby('panel_id').size()==9).all()
assert not windows.duplicated(['panel_id','bp']).any()
diff=abs(50*windows.AC/windows.n-windows.published_approx_pct)
np.testing.assert_allclose(diff,windows.abs_error_pp,atol=1e-7)
mae=diff.groupby(windows.panel_id).mean()
np.testing.assert_allclose(mae,leads.set_index('panel_id').loc[mae.index,'mae_pp'],atol=1e-7)
print('Median per-lead mean absolute frequency discrepancy (pp)',mae.median())
pairs=read('FigS3_All')
assert len(pairs)==3772 and (pairs.screen==((pairs.d1*pairs.d2<0)&(pairs.d1.abs()>=5)&(pairs.d2.abs()>=5)&(pairs.net.abs()<=1))).all()
key=['chrom','pos','ref','ALT1','ALT2']
screened=read('Examples19')
assert len(screened)==19 and (screened.sum_95CI_inside_1pp==((screened.sum_lo95>-1)&(screened.sum_hi95<1))).all()
cols=[w+'_'+k+'_pct' for w in ['early','middle','recent'] for k in ['ALT1','ALT2']]
audit=screened.merge(pairs[key+cols],on=key,validate='1:1').merge(read('RankSites')[key+['observed_order']],on=key,how='left',validate='1:1')
assert len(audit)==19 and audit.observed_order.notna().sum()==14
for w in ['early','middle','recent']:
 np.testing.assert_allclose(audit[w+'_ALT1_pct']+audit[w+'_ALT2_pct'],audit[w+'_sum'],atol=1e-6)
print('Intervals contained within ±1 pp:',audit.sum_95CI_inside_1pp.sum(),'of',len(audit))
save(audit,'ScreenedSites')
unadj=read('TimeOrderSites')
five=unadj[['oldest_unadjusted_pp','early_unadjusted_pp','middle_unadjusted_pp','recent_unadjusted_pp','modern_gap_pp']].to_numpy()
np.testing.assert_array_equal((five>0).sum(0),read('TimeOrder').ALT2_leads)
assert ((five.max(1)>0)&(five.min(1)<0)).sum()==375
assert len(read('RankSites').query('observed_order=="Order varies"'))==157
assert np.allclose(mix+cond,z['EAS',.01,'cumulative','cross']-z['AFR',.01,'cumulative','cross'])
# Class labels are fixed. Every measurement stays with its original base.
time=read('TimeFrequencies')
periods=['oldest','early','middle','recent','modern']
key2=['chrom','pos']
assert (time.groupby('role').size().to_dict()=={'REF':94,'ALT1':3456,'ALT2':3456,'ALT3':9})
assert not time.duplicated(key2+['role']).any()
assert (pairs.coding=='split_ALT_records').all()
ordered=read('TimePairCounts').set_index(key2)
bands=read('TimeBands')
links=read('TimeBandLinks')
trans=[];changes=[]
for role,t0 in time.groupby('role'):
 a=t0.set_index(key2)
 af=a[[n+'_pct' for n in periods]].to_numpy()
 if role in ['ALT1','ALT2']:
  o=ordered.loc[a.index]
  np.testing.assert_array_equal(o[role].values,a.base.values)
  np.testing.assert_allclose(af,np.array([100*o[n+'_'+role+'_AC']/o[n+'_AN'] for n in periods]).T,atol=1e-7)
 b=np.searchsorted([1,5,20,50],af,side='right')
 for i,stage in enumerate(periods):
  bb=bands.query('role==@role and period==@stage').iloc[0]
  np.testing.assert_array_equal(np.bincount(b[:,i],minlength=5),[bb['band_'+str(h)] for h in range(5)])
  np.testing.assert_allclose(np.median(af[:,i]),bb.median_pct,atol=1e-7)
 for l,r in [(0,1),(1,2),(2,3),(3,4),(0,3),(0,4)]:
  ll,rr=periods[l],periods[r]
  grid=np.bincount(5*b[:,l]+b[:,r],minlength=25).reshape(5,5)
  if r==l+1:
   src0=links.query('role==@role and start==@ll and end==@rr').pivot(index='band_from',columns='band_to',values='sites')
   np.testing.assert_array_equal(grid,src0.to_numpy())
  for k in range(5):
   for j in range(5):trans.append(dict(role=role,start=ll,end=rr,band_from=k,band_to=j,n=grid[k,j]))
  changes.append(dict(role=role,start=ll,end=rr,n=len(b),different=int((b[:,l]!=b[:,r]).sum()),higher=int((b[:,l]<b[:,r]).sum()),lower=int((b[:,l]>b[:,r]).sum()),source_below1=grid[0].sum(),end_below1=grid[:,0].sum(),up_across_1=grid[0,1:].sum(),down_across_1=grid[1:,0].sum()))
save(changes,'FrequencyMoves')
save(trans,'FrequencyLinks')
from figures import draw
draw(src,dest,root/'Figures')
