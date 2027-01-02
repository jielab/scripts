"""Nested family validation for LE8-Former. Two distinct time origins.
All transformations and proxy screens are confined to outer fitting families.
"""
from pathlib import Path
from collections import defaultdict
import sys,os,tempfile,subprocess,json,copy,time,shutil
import numpy as np
import pandas as pd
from scipy.special import expit
from threadpoolctl import threadpool_limits
from cohort import SCORES
from metrics import censoring,platt,baseline_row,auc
from predict import features,fit_risk
from proxy_seek import proxy_seek,clinical
from validation import partition,roles,contrast,run_folds
from landmark import extract
from masked import flags
from tails import topk,twins

def zscale(X,fit,raw=False):
    X=np.asarray(X,dtype=float)
    if X.ndim==1:X=X[:,None]
    if not X.shape[1]:return X.astype('f')
    count=np.isfinite(X[fit]).sum(0)
    mean=np.nansum(X[fit],axis=0)/np.maximum(count,1)
    a=np.where(np.isfinite(X),X-mean,0.)
    sd=a[fit].std(0)
    a=np.divide(a,sd,out=np.zeros_like(a),where=sd>1.e-7)
    return np.clip(a,-6,6).astype('f')

def record(tables,key,meta,**kw):
    tables[key].append({**meta,**kw})

def neural(d,u,designs,o,fit,tmp,meta,tables):
    stage=getattr(o,'gpu_stage',None)
    fold=meta['cohort']+'.%02d'%meta['fold']
    if not stage:raise RuntimeError("Run prepare_cv_folds before train_transformer")
    ix={k:np.flatnonzero(d.role.eq(k)) for k in ('fit','tune','calibrate','test')}
    y=d.case.to_numpy(float);w=d.w.to_numpy(float)
    opts=dict(epochs=o.epochs,patience=o.patience,batch=o.former_batch,device=o.former_device,
              seed=o.seed+meta['fold']*217,designs=[])
    use=fit|d.role.eq('tune').to_numpy()
    dst=Path(stage)/'input'/fold
    dst.mkdir()
    save=np.savez_compressed
    empty=np.empty((len(d),0),np.float32)
    lag=d.elapsed.to_numpy() if 'elapsed' in d else np.zeros(len(d))
    save(dst/'common.npz',**ix,y=np.where(use,y,np.nan),w=np.where(use,w,0),
        c=zscale(u['c'],fit),g=zscale(u['own'],fit),dt=lag[:,None])
    for k,a in designs.items():
        vals=a['tokens'];xx=np.column_stack(vals)
        widths=[1 if v.ndim==1 else v.shape[1] for v in vals]
        assert len(widths)==8 and sum(widths)==xx.shape[1]
        opts['designs'].append(dict(name=k,widths=widths,uniform=a.get('uniform',False),pgs=a.get('pgs',True),permute=a.get('permute',False)))
        save(dst/(k+'.npz'),x=zscale(xx,fit),img=zscale(a.get('img',empty),fit),
                 h=zscale(a.get('history',empty),fit),pen=a.get('pen',empty))
    (dst/'settings.json').write_text(json.dumps(opts))
    np.savez_compressed(Path(stage)/'private'/(fold+'.weights.npz'),w=w)
    return {}

def evaluate_logits(dst,ix,y,w,meta,tables,designs):
    logs=json.loads((dst/'done.json').read_text())
    if [r['model'] for r in logs]!=[v['name'] for v in designs]:
        raise ValueError('Different model list in returned predictions')
    result={}
    for r,design in zip(logs,designs):
        k=r['model']
        with np.load(dst/(k+'.out.npz')) as z:
            c=ix['calibrate'];te=ix['test']
            if z['cal'].shape!=c.shape or z['test'].shape!=te.shape or not np.isfinite(z['cal']).all():
                raise ValueError('Invalid calibration or test output '+k)
            if design['permute'] and not all('perm_'+str(j) in z for j in range(8)):
                raise ValueError('Missing explanations '+k)
            b,s=platt(y[c],w[c],z['cal'].astype(float))
            ok=np.isfinite(b+s) and s>0
            if not ok:b,s=0.,1.
            def prob(key):return expit(b+s*np.clip(z[key].astype(float),-25,25))
            p=result[k]=prob('test')
            if not np.isfinite(p).all():raise ArithmeticError('Nonfinite risk '+k)
            record(tables,'training',meta,**r,calibrated=ok,intercept=b,slope=s)
            for key in z.files:
                if not key.startswith('perm_'):continue
                label=key[5:]
                if label.isdigit():label=SCORES[int(label)]
                pq=prob(key)
                if pq.shape!=te.shape or not np.isfinite(pq).all():raise ValueError('Invalid permutation')
                record(tables,'permutation',meta,model=k,token=label,
                      auc_loss=auc(y[te],w[te],p)-auc(y[te],w[te],pq),
                      brier_increase=np.mean(w[te]*((pq-y[te])**2-(p-y[te])**2)))
    return result

def proxy(d,X,names,im,fit,o,meta,t):
    # No disease labels, censoring variables, outcome scores or test labels enter selection.
    settings=copy.copy(o);settings.outer_folds=o.stack_folds
    Y=d[[k+'.pts' for k in SCORES]].to_numpy(float)
    masks=dict(blood=np.ones(X.shape[1],bool),
               probe_diet_nmr=np.array([x.startswith('met.') for x in names]))
    if not masks['probe_diet_nmr'].any():raise ValueError('No NMR features')
    def learn(a,n,m):
        pred,b,g,_=proxy_seek(a,Y,d.group,fit,n,settings,SCORES,m,False)
        if not b.empty:t['weights'].extend([{**meta,**{'inner_fold':r.pop('fold')},**r} for r in b.to_dict('records')])
        for (tag,domain),v in g.groupby(['panel','domain']):
            idx=SCORES.index(domain)
            te=d.role.eq('test').to_numpy()
            u=Y[te,idx];p=pred[tag][te,idx]
            record(t,'recovery',meta,panel=tag,component=domain,n=len(u),
                  sse=float(((u-p)**2).sum()),null_sse=float(((u-Y[fit,idx].mean())**2).sum()),
                  sae=float(abs(u-p).sum()),empty_folds=int((v.markers==0).sum()),total_folds=len(v))
            if v.markers.eq(0).any() and (tag!='blood' or domain in ('pa','smoke','sleep')):
                raise Unavailable('empty_proxy_'+tag+'_'+domain)
        return pred,b
    pred,b=learn(X,names,masks)
    proxies=list((1-pred['blood']/100).T)[:4]
    proxies[0]=1-pred['probe_diet_nmr'][:,0]/100
    # YS is the union over all eight screened components, with no endpoint supervision.
    # A fixed eight-marker control comes from markers never retained by a pillar.
    keep=set(b.marker)
    other=[i for i,k in enumerate(names) if k not in keep and np.isfinite(X[fit,i]).mean()>=.8]
    extra=None
    if len(other)>=8:
        rng=np.random.default_rng(o.seed+meta['fold'])
        take=rng.choice(other,8,replace=False)
        extra=X[:,take]
        for k in take:record(t,'complement',meta,marker=names[k],available=len(other),YS=len(keep))
    if im is None:return proxies,{},extra
    nm=np.array(['img.'+k for k in im.columns])
    mask=np.ones(len(nm),bool)
    preds,_=learn(im.to_numpy(dtype='f'),nm,dict(probe_pa_image=mask,probe_bp_image=mask))
    return proxies,dict(pa=1-preds['probe_pa_image'][:,1]/100,bp=1-preds['probe_bp_image'][:,7]/100),extra

class Unavailable(Exception):pass

def onefold(d,names,o,tmp,t,meta,X=None,markers=None,im=None,hist=None):
    fit=d.role.eq('fit').to_numpy();test=d.role.eq('test').to_numpy()
    agecols=names+(['elapsed'] if im is not None else [])
    u=clinical(d,agecols,o.endpoint['trait'],meta['years'])
    x=u['x'];g=u['own'];c=u['c']
    scores={};pairs=[];design={}
    def fit_linear(key,A):
        p,log,_=fit_risk(d,A)
        scores[key]=p[test]
        record(t,'training',meta,model=key,**log)
    def compare(a,b,kind):pairs.append((a,b,kind))
    for k in ('M2','M4'):
        A,_=features(c,x,SCORES,g,k=='M4')
        fit_linear(k,A)
        del A
    compare('M4','M2','reweight')
    pts=list(x.T)
    design['T_score']=dict(tokens=pts,permute=True)
    compare('T_score','M4','architecture')
    groups={}
    for name,pct,valid,hit,info in flags(d,fit):
        if pct!=95 or name not in ('BMI','LDL','BP','Any_of_3'):continue
        groups[name]=(valid,hit)
        record(t,'thresholds',meta,component=name,**info)
    valid,high=groups['Any_of_3']
    strata=np.where(valid,high.astype(int),-1)
    if X is None:
        pen=np.column_stack([groups[k][1] for k in ('BMI','LDL','BP')]).astype(float)
        pen=np.column_stack([pen,(pen.sum(1)>=2).astype(float)])
        design['U_score']=dict(tokens=pts,uniform=True)
        compare('T_score','U_score','adaptive_attention')
        design['T_tail']=dict(tokens=pts,pen=pen,permute=True)
        compare('T_tail','T_score','penalty')
        compare('T_tail','M4','joint')
    else:
        pr,ip,extra=proxy(d,X,markers,im,fit,o,meta,t)
        raw=[d[k].to_numpy(float) for k in ('bmi','nonhdl','hba1c_ngsp')]
        raw.append(d[['sbp','dbp']].to_numpy(float))
        objective=pr+raw
        # Use objective raw physiological measurements; no medication or self-reported diabetes flags.
        design['T_blood']=dict(tokens=objective,permute=True)
        design['T_diet']=dict(tokens=[pr[0]]+pts[1:])
        design['T_raw4']=dict(tokens=pts[:4]+raw)
        compare('T_diet','T_score','diet_NMR')
        compare('T_blood','T_raw4','behaviour')
        compare('T_blood','T_score','joint')
        compare('T_blood','M4','joint')
        if extra is not None:
            design['T_plus']=dict(tokens=objective,img=extra)
            compare('T_plus','T_blood','non_YS_control')
        def linear(key,tokens,more=()):
            fit_linear(key,np.column_stack([c,g,zscale(np.column_stack([*tokens,*more]),fit)]))
        linear('L_blood',objective)
        compare('T_blood','L_blood','architecture')
        if im is not None:
            # Select IDPs by training availability, with fit-only imputation. All
            # inputs are available at the same index as every comparator.
            ids=im.to_numpy(float)
            ix=np.flatnonzero(np.isfinite(ids[fit]).mean(0)>=.50)
            if len(ix)<1:raise Unavailable('no_IDPs_measured_in_half_of_fit')
            a=ids[:,ix]
            for j in ix:record(t,'IDPs',meta,marker=im.columns[j],n_fit=int(im.iloc[fit,j].notna().sum()))
            for k,j in [('pa',1),('bp',7)]:
                v=pts.copy();v[j]=ip[k]
                design['T_'+k]=dict(tokens=v)
                compare('T_'+k,'T_score',k+'_image_replacement')
            v=objective.copy();v[1]=ip['pa']
            design['T_imgPA']=dict(tokens=v)
            compare('T_imgPA','T_blood','image_vs_blood_PA')
            design['T_full']=dict(tokens=v,img=a,permute=True)
            design['U_full']=dict(tokens=v,img=a,uniform=True)
            compare('T_full','U_full','adaptive_attention')
            design['T_addMRI']=dict(tokens=objective,img=a)
            compare('T_addMRI','T_blood','MRI_keep_PA')
            compare('T_full','T_addMRI','image_PA_given_MRI')
            compare('T_full','T_imgPA','direct_image')
            compare('T_full','T_blood','image_increment')
            compare('T_full','T_score','joint')
            compare('T_full','M4','joint')
            design['T_noBP']=dict(tokens=v[:7]+[ip['bp']],img=a)
            compare('T_noBP','T_full','BP_withdrawal')
            design['T_noPGS']=dict(tokens=v,img=a,pgs=False)
            compare('T_full','T_noPGS','PGS')
            linear('L_full',v,[a])
            compare('T_full','L_full','architecture')
            if hist is not None:
                design['T_history']=dict(tokens=v,img=a,history=hist,permute=True)
                compare('T_history','T_full','history_update')
    scores.update(neural(d,u,design,o,fit,tmp,meta,t))
    return scores,pairs,strata[test],g[test]

def summary(d,o,t,meta,scores,pairs,strata,weights,g,fold_stats):
    y=d.case.to_numpy(float);fam=pd.factorize(d.group)[0]
    for s,mask in [('all',np.ones(len(y),bool)),('P95',strata==1),('non_extreme',strata==0)]:
        w=weights[mask];z=y[mask];groups=fam[mask]
        hdr=dict(meta,stratum=s,n=int(mask.sum()),events=int(z.sum()),evaluable=int((w>0).sum()))
        ok=min(np.sum((w>0)&(z==v)) for v in (0,1))>=10
        for key,pp in scores.items():
            p=pp[mask]
            row=dict(status='descriptive_sparse' if not ok else 'ok')
            if ok:
                row.update(baseline_row(z,w,p))
                # Exactly one tenth is alerted, allocating fractional weight at ties.
                k=max(1,round(len(z)*.1));alert=topk(p,k)
                row.update(ppv=float((w*z)@alert/(w@alert)) if w@alert else np.nan,
                    recall=float((w*z)@alert/(w@z)),alerts=k)
                for level in (.05,.10):
                    row['net_per_1000_at_'+str(int(100*level))]=float(
                        np.mean((p>=level)*w*(z-(1-z)*level/(1-level)))*1000)
            record(t,'metrics',hdr,model=key,**row)
        if not ok:continue
        for r in contrast(z,w,groups,{k:v[mask] for k,v in scores.items()},pairs):
            k=(r['model'],r['reference'])
            vals=fold_stats[k]
            record(t,'contrasts',hdr,**r,positive_folds_all=sum(v>0 for v in vals),
                   evaluable_folds_all=len(vals),primary=(s=='all' and (
                        (meta['cohort']=='clinical' and k==('T_score','M4')) or
                        (meta['cohort']=='blood' and k==('T_blood','T_raw4')) or
                        (meta['cohort']=='scan' and k==('T_full','T_blood')))))
    age=d.age.to_numpy()
    total=d[[k+'.pts' for k in SCORES]].sum(1).to_numpy()
    keys=[d.sex.to_numpy(),age//5,np.digitize(g,[-1,0,1]),np.round(total,6)]
    r=twins(y,weights,fam,strata==1,strata==0,keys,age,g,total/8,o.seed)
    r['RR']=r['flag_risk']/r['reference_risk'] if r['reference_risk']>0 else np.nan
    r['effect_gate']=r['RR']>=1.5 and r['risk_difference']>=.10
    r['mean_abs_gap_total']=r.pop('mean_abs_gap_other7_mean',np.nan)*8
    r['diff_total']=r.pop('diff_other7_mean',np.nan)*8
    record(t,'matched',meta,**r)
    from tails import pair_indices
    l,b=pair_indices(strata==1,strata==0,keys,age,g,fam,o.seed)
    use=(weights[l]>0)&(weights[b]>0)&(y[l]!=y[b])
    for key,p in scores.items():
        diff=((p[l]-p[b])*(y[l]-y[b]))[use]
        record(t,'matched_ranking',meta,model=key,discordant=len(diff),correct=int((diff>0).sum()),
               tied=int((diff==0).sum()),concordance=float(np.mean((diff>0)+.5*(diff==0))) if len(diff) else np.nan)

def _former_fold(j,o,frame,basic,tmp,meta,ids,X,names,im,hist):
    start=time.monotonic()
    d=frame.copy(deep=False)
    d['role']=roles(ids,j)
    test=ids==j
    m=dict(meta,fold=j+1)
    row=dict(m,n_fit=(d.role=='fit').sum(),n_test=test.sum(),events=d.case[test].sum(),
             threads=o.cores,device=o.former_device)
    sizes=d.groupby('role')[['case','control']].sum().min(axis=1)
    local=defaultdict(list)
    result=None
    reason='ok'
    if min(sizes.get('fit',0)/20,sizes.get('tune',0)/2,sizes.get('calibrate',0)/2)<1 or not test.any():
        reason='sparse_train_or_calibration'
    else:
        try:
            with threadpool_limits(limits=o.cores):
                result=onefold(d,basic,o,tmp,local,m,X,names,im,hist)
                result=(*result,d.w.to_numpy()[test],sizes.get('test',0)>0)
        except (Unavailable,ValueError) as exc:
            if not isinstance(exc,Unavailable) and 'Insufficient censoring support' not in str(exc):raise
            reason=str(exc)
    row.update(status=reason,seconds=time.monotonic()-start)
    print('[LE8-Former]',o.endpoint['trait'],meta['cohort'],j+1,'/10',int(test.sum()),
          'held out',reason,round(row['seconds'],2),'s',flush=True)
    return j,row,local,result

def rotate(d,basic,o,tmp,t,cohort,X=None,names=None,im=None,hist=None):
    meta=dict(cohort=cohort,years=o.image_years if im is not None else o.horizon)
    ids=partition(d.group,o.seed)
    if pd.Series(ids).groupby(d.group.to_numpy()).nunique().max()!=1:raise ValueError('Family leakage')
    cols=list(dict.fromkeys(['group','time','case','control','event','competing',
                             o.endpoint['trait']+'.pgs']+basic+[k+'.pts' for k in SCORES]+[
        col for col in ('age','sex','elapsed','bmi','nonhdl','sbp','dbp','bb_LDL','hba1c_ngsp') if col in d]))
    inputs=(d[cols],basic,tmp,meta,ids,X,names,im,hist)
    parts=run_folds(_former_fold,inputs,o,tmp,o.endpoint['trait']+' former '+cohort,neural=True)
    from accelerator import stage_cohort
    return stage_cohort(d,ids,parts,meta,o,t)

def pool(d,o,t,meta,ids,parts):
    """Same paired prediction and calibration analysis for either execution path."""
    bank={};ref=None;n=len(d);seen=np.zeros(n,int);w=np.zeros(n);gg=np.zeros(n)
    strata=np.full(n,-1);fold_stats=defaultdict(list)
    why='complete'
    for j,row,local,result in parts:
        t['folds'].append(row)
        for key,items in local.items():t[key].extend(items)
        if result is None:
            why=row['status']
            continue
        test=ids==j
        m=dict(meta,fold=j+1)
        scores,pairs,st,g,weights,has_both=result
        if ref is None:ref=pairs
        if pairs!=ref:
            if set(ref).symmetric_difference(pairs)-{('T_plus','T_blood','non_YS_control')}:
                raise ValueError('Contrast design changed across folds')
            ref=[v for v in ref if v in pairs]
        w[test]=weights;gg[test]=g;strata[test]=st
        for k,p in scores.items():
            if len(p)!=test.sum() or not np.isfinite(p).all():raise ValueError('OOF risk missing')
            bank.setdefault(k,np.full(n,np.nan))[test]=p
        yy=d.case.to_numpy(float)[test]
        if has_both:
            for a,b,tag in pairs:
                dv=auc(yy,w[test],scores[a])-auc(yy,w[test],scores[b])
                record(t,'paired_folds',m,model=a,reference=b,gain=dv)
                fold_stats[(a,b)].append(dv)
        seen[test]+=1
    del parts
    ready=(seen==1).all()
    record(t,'coverage',meta,n=n,events=int(d.case.sum()),once=int((seen==1).sum()),
        repeated=int((seen>1).sum()),status=why,unclassified_tail=int((strata<0).sum()))
    if not ready:return why
    if 'T_plus' in bank and not np.isfinite(bank['T_plus']).all():
        del bank['T_plus']
    if any(not np.isfinite(x).all() for x in bank.values()):raise AssertionError('Incomplete arms')
    summary(d,o,t,meta,bank,ref,strata,w,gg,fold_stats)
    return 'complete'

def run(d,basic,o,out,tmp,assay):
    """Call once per CVD. Existing baseline validation stays independent."""
    t=defaultdict(list)
    def save():
        for k,v in t.items():
            if v:pd.DataFrame(v).to_csv(out/('former_'+k+'.csv'),index=False)
    status={}
    from accelerator import begin
    begin(o,tmp)
    with threadpool_limits(limits=min(o.cores,4)):
        if o.former in ('all','clinical'):
            status['clinical']=rotate(d.copy(),basic,o,tmp,t,'clinical')
        if o.former in ('all','objective'):
            cols=['bmi','nonhdl','hba1c_ngsp','sbp','dbp']
            if assay is None or not set(cols).issubset(d):
                status['objective']='missing_assays_or_raw_physiology'
                record(t,'coverage',dict(cohort='blood'),status=status['objective'])
            else:
                good,X,names=assay
                good=good&np.isfinite(d[cols]).all(axis=1).to_numpy()&(d[cols]>0).all(axis=1).to_numpy()
                if o.imaging!='off':
                    item=extract(d,good,o,t)
                    if item is not None:
                        idx,v,im,hist=item
                        status['scan']=rotate(v,basic,o,tmp,t,'scan',X[idx],names,im,hist)
                    else:status['scan']=t['scan_flow'][-1]['status']
                if good.sum():
                    status['blood']=rotate(d.loc[good].reset_index(drop=True),basic,o,tmp,t,'blood',X[good],names)
                else:
                    status['blood']='no_complete_raw_physiology'
                    record(t,'coverage',dict(cohort='blood'),status=status['blood'])
    save()
    print('[LE8-Former] status',status,flush=True)
    if o.imaging=='required' and status.get('scan') not in ('complete','prepared'):
        raise ValueError('Requested imaging validation failed: '+str(status))
    return json.dumps(status)
