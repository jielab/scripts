"""Landmark analyses inspired by HealthFlux. No imported embeddings or omics risk inputs.

A transparent, exponentially decaying event state with unit jumps at non-target
ICD events. Each comparison uses the same risk set, censoring and family split.
"""
from contextlib import closing
import json,re,sqlite3
import numpy as np
import pandas as pd
from scipy.special import expit
from metrics import auc,platt,censoring
from predict import curve,logistic
from deep import moment

CVD={'cvd_cad':'I2[0-5]','cvd_afib':'I48','stroke_i':'I63'}
CHANNELS=['circulatory','metabolic','renal','respiratory','other']
def windows(lag,end):
    cuts=[lag]+[v for v in (2.,5.) if lag<v<end]+[end]
    return list(dict.fromkeys([(lag,end)]+list(zip(cuts,cuts[1:]))))

def code_filter(pattern,y):
    """Expand full ICD patterns to all matching ICD3 prefixes, conservatively."""
    if pattern=='synthetic':pattern=CVD.get(y,'')
    if not pattern:raise ValueError('Missing ICD exclusion pattern')
    rx=re.compile('(?:'+pattern+')')
    blocked=set()
    for c in 'ABCDEFGHIJKLMNOPQRSTUVWXYZ':
        for i in range(100):
            k=c+str(i).zfill(2)
            if rx.match(k) or any(rx.match(k+j) for j in '0123456789'):blocked.add(k)
    if not blocked:raise ValueError('Cannot map endpoint to ICD3')
    return blocked

def histories(root,d,starts,y,pattern):
    meta=json.loads((root/'meta.json').read_text())
    mode=meta['event_source_mode']
    if mode not in ('dated_long_events','hospital_episode_records'):
        raise ValueError('requires_recurrent_events_'+str(mode))
    blocked=code_filter(pattern,y)
    ids=pd.Index(d.eid.astype(str))
    if not ids.is_unique:raise ValueError('duplicate_ID')
    base=pd.to_datetime(d.date_attend).to_numpy(dtype='datetime64[D]').astype('int64')
    with closing(sqlite3.connect((root/'cohort.sqlite').resolve().as_uri()+'?mode=ro',uri=True)) as db:
        person=pd.read_sql_query('SELECT eid,baseline_day,exit_day,death_day FROM participants',db)
        person=person.set_index('eid').reindex(ids)
        aligned=person.baseline_day.to_numpy()==base
        end=np.fmin(person.exit_day.to_numpy(float),person.death_day.to_numpy(float))
        anchors={l:base+int(np.floor(l*365.25)) for l in starts}
        masks={l:aligned&(end>anchor) for l,anchor in anchors.items()}
        if min(x.sum() for x in masks.values())<100:raise ValueError('few_aligned_participants')
        # Axis 2 is cumulative, slow decay, fast decay and 365-day blackout (slow).
        cube={l:np.zeros((len(ids),len(CHANNELS),4),np.float32) for l in starts}
        for chunk in pd.read_sql_query('SELECT eid,day,code FROM events WHERE day < ?',
                db,params=(int(max(z.max() for z in anchors.values())),),chunksize=250000):
            code=chunk.code.astype(str).str.upper().str[:3]
            use=code.str.fullmatch(r'[A-Z][0-9]{2}')&~code.isin(blocked)
            ri=ids.get_indexer(chunk.eid)
            k=(ri>=0)&use.to_numpy()
            if not k.any():continue
            ix=ri[k];day=chunk.day.to_numpy(dtype=np.int64)[k]
            top=code[k].str[0].map({'I':0,'E':1,'N':2,'J':3}).fillna(4).to_numpy(int)
            for l,anchor in anchors.items():
                valid=masks[l][ix]&(day<anchor[ix])
                j,h=ix[valid],top[valid]
                gap=anchor[j]-day[valid]
                slow=np.exp(-gap/(365.25*3))
                for m,v in enumerate([1.,slow,np.exp(-gap/182.625),slow*(gap>365)]):
                    np.add.at(cube[l][:,:,m],(j,h),v)
    return masks,cube,dict(mode=mode,aligned=int(aligned.sum()),excluded_icd='|'.join(sorted(blocked)))

def label(d,ix,l,h,death):
    z=d.iloc[ix][['role','event','time','died','group']].reset_index(drop=True).copy()
    z['time']-=l
    H=h-l
    z['case']=(z.event.eq(1)&z.time.le(H)).astype(int)
    z['competing']=z.died&z.time.le(H)&(death=='competing')
    z['control']=z.time.gt(H)|z.competing|(z.time.eq(H)&z.event.eq(0))
    return z

def fit_state(z,X,w):
    role=z.role.to_numpy()
    y=z.case.to_numpy()
    fit=(role=='fit')&(w>0)
    cal=(role=='calibrate')&(w>0)
    test=role=='test'
    v=cal|test
    pred=logistic(X,y,w,fit,v)
    a,b=platt(y[cal],w[cal],pred[cal[v]])
    if not np.isfinite(a+b):raise ValueError('calibration_failed')
    return expit(a+b*np.clip(pred[test[v]],-25,25))

def summarize_modules(report,innovations,held,e,groups,meta,reference=None):
    # A per-person product, not a mediator effect. Keep the same locked
    # innovation when asking how much updating the medical history absorbs.
    for scope,(rows,panels) in innovations.items():
        pos=pd.Index(rows).get_indexer(held)
        use=pos>=0
        if use.sum()<80 or (e[use]>0).sum()<20 or (e[use]<0).sum()<20:continue
        vals={key:v[pos[use]] for key,v in panels.items() if key in
              ('YS','NS','YSP','YS_blind','fixed_raw','fixed_clean','fixed_protected','high_raw','high_clean') or '_axis' in key}
        for a,b in [('fixed_clean','fixed_raw'),('fixed_protected','fixed_raw'),('high_clean','high_raw')]:
            if a in vals and b in vals:vals[a+'_minus_raw']=vals[a]-vals[b]
        vals={k:v for k,v in vals.items() if k.endswith('_distal')==(meta['model']=='mean')}
        if not vals:continue
        V=np.column_stack(list(vals.values())).astype(float)
        names=[(k,j+1) for k,v in vals.items() for j in range(v.shape[1])]
        for contrast,res in [('residual',e),('change_vs_profile',e-reference if reference is not None else None)]:
            if res is None:continue
            b,se,p=moment(V*res[use,None],groups[use])
            for j,(panel,k) in enumerate(names):
                report.append(dict(**meta,scope=scope,panel=panel,component=k,contrast=contrast,n=use.sum(),
                    events=int((e[use]>0).sum()),moment=b[j],se=se[j],p=p[j]))

def run(o,y,d,u,innovations,out):
    periods=windows(o.lag,o.horizon)
    starts=sorted(set(l for l,h in periods))
    history=None;status='disabled' if o.flux=='off' else 'outside_auto_CVD'
    audit={}
    if o.flux=='required' or (o.flux=='auto' and y in CVD):
        try:
            history=histories(o.flux_root,d,starts,y,o.endpoint['icd10'])
            audit=history[2]
            status='dated_history'
        except (OSError,ValueError,KeyError,sqlite3.Error,pd.errors.DatabaseError) as error:
            if o.flux=='required':raise
            status='unavailable_'+type(error).__name__
            audit['reason']=str(error)[:300]
    print('Landmarks',y,status,audit,flush=True)
    pd.DataFrame([dict(status=status,**audit)]).to_csv(out/'flux_input.csv',index=False)
    results=[];residuals=[];flow=[];transitions=[]
    for l,h in periods:
        at_risk=(d.time.to_numpy()>l)
        ix=np.flatnonzero(at_risk if history is None else at_risk&history[0][l])
        z=label(d,ix,l,h,o.death)
        te=z.role.eq('test').to_numpy()
        held=ix[te]
        meta=dict(start_year=l,end_year=h,history=status)
        entry=dict(meta,eligible=int(at_risk.sum()),aligned=len(ix),n_test=len(held),
                   cases=int(z.case[te].sum()),controls=int(z.control[te].sum()),status='ok')
        flow.append(entry)
        counts=z.groupby('role')[['case','control']].sum()
        if any(k not in counts.index or counts.loc[k].min()<n for k,n in [('fit',40),('calibrate',10),('test',10)]):
            entry['status']='sparse';continue
        try:w=censoring(z,h-l)
        except ValueError:
            entry['status']='censoring_support';continue
        Y=z.case.to_numpy()[te];W=w[te];group=z.group.to_numpy()[te]
        common=np.column_stack([u['c'][ix],u['own'][ix]])
        profile=np.column_stack([common,curve(u['x'][ix])])
        models={'mean':curve(u['mean'][ix]),'profile':None}
        if history is not None:
            state=history[1][l][ix]
            models.update(count=np.log1p(state[:,:,0]),blackout=np.log1p(state[:,:,3]),
                decay=np.log1p(state[:,:,1]),dual=np.log1p(state[:,:,1:3].reshape(len(ix),-1)))
            if l>starts[0]:
                prev=history[1][starts[0]][ix]
                models['frozen']=np.log1p(prev[:,:,1:3].reshape(len(ix),-1))
                # The first landmark precedes L. These intermediate events are
                # only used as descriptive outcomes in survivors at L.
                for scope,(rows,panels) in innovations.items():
                    pos=pd.Index(rows).get_indexer(held);ok=pos>=0
                    if ok.sum()<100:continue
                    for j,system in enumerate(CHANNELS):
                        new=(state[te,j,0]-prev[te,j,0])[ok]>0
                        if min(new.sum(),(~new).sum())<20:continue
                        for key,v in panels.items():
                            if key not in ('YS','NS','fixed_raw','fixed_clean') and '_axis' not in key:continue
                            b,se,p=moment(v[pos[ok]]*(new-new.mean())[:,None],group[ok])
                            for k in range(len(b)):
                                transitions.append(dict(from_year=starts[0],through_year=l,system=system,
                                    scope=scope,panel=key,component=k+1,n=len(new),new_records=new.sum(),
                                    covariance=b[k],se=se[k],p=p[k]))
        computed={}
        for key,extra in models.items():
            X=profile if key=='profile' else np.column_stack([common if key=='mean' else profile,extra])
            try:pred=fit_state(z,X,w)
            except ValueError as exc:
                results.append(dict(meta,model=key,status=str(exc)));continue
            computed[key]=pred
            loss=(Y-pred)**2
            val=auc(Y,W,pred)
            r=dict(meta,model=key,status='ok',n=len(Y),cases=int(Y.sum()),AUC=val,
                Brier=np.average(loss,weights=W),observed=np.average(Y,weights=W),predicted=pred.mean())
            results.append(r)
            if key=='mean':
                summarize_modules(residuals,innovations,held,W*(Y-pred),group,dict(meta,model=key))
            elif 'profile' in computed:
                ref=computed['profile']
                summarize_modules(residuals,innovations,held,W*(Y-pred),group,dict(meta,model=key),
                                  None if key=='profile' else W*(Y-ref))
        for key,ref in [('profile','mean'),('dual','profile'),('dual','count'),('dual','frozen'),
                        ('decay','blackout'),('dual','decay'),('blackout','profile')]:
            if key not in computed or ref not in computed:continue
            p0,p1=computed[ref],computed[key]
            dx=(Y-p0)**2-(Y-p1)**2
            diff=np.average(dx,weights=W)
            _,se,_=moment(W*(dx-diff)/W.mean(),group)
            from scipy.stats import norm
            pv=2*norm.sf(abs(diff)/se[0]) if se[0]>0 else np.nan
            results.append(dict(meta,model=key,reference=ref,status='paired',n=len(Y),cases=Y.sum(),
                delta_AUC=auc(Y,W,p1)-auc(Y,W,p0),Brier_improvement=diff,se=se[0],p=pv))
    for key,rows in [('windows',flow),('prediction',results),('molecular',residuals),('transition',transitions)]:
        if rows:pd.DataFrame(rows).to_csv(out/('flux_'+key+'.csv'),index=False)
    return status
