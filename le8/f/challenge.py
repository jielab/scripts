"""Pressure tests of same-total matching. No disease label is read in this file."""
import numpy as np
import pandas as pd
from scipy.stats import norm
from threadpoolctl import threadpool_limits
from identity import pairs, wins, testwins, regress
from predict import curve
from cohort import SCORES
from pathway import gmt,symbol

def emit(out,name,records):
    if records:pd.DataFrame(records).to_csv(out/('stress_'+name+'.csv'),index=False)

def difference(a,b):
    t=np.asarray(a)-np.asarray(b)
    if len(t)<20:return dict(status='sparse',n=len(t))
    delta=t.mean();se=t.std(ddof=1)/np.sqrt(len(t))
    return dict(n=len(t),status='ok',delta=delta,lower=delta-1.96*se,upper=delta+1.96*se,
                p=2*norm.sf(abs(delta/se)) if se>0 else 1.)

def design(u,ix,train,task):
    x=u['x'][ix].astype(float)
    B=np.column_stack([np.ones(len(ix)),u['c'][ix],u['own'][ix],curve(x.mean(1))])
    if task=='behaviour':
        B=np.column_stack([B,curve(x[:,4:])]);x=x[:,:4]
    if task=='behaviour_without_nicotine':
        B=np.column_stack([B,curve(x[:,[2,4,5,6,7]])]);x=x[:,[0,1,3]]
    F=curve(x).astype(float)
    F-=F[train].mean(0)
    return B,F

class Decoder:
    """Train-only projection operators cached across the randomized refits."""
    def __init__(self,B,F,tr,te):
        self.B=B.astype(float);self.tr=tr;self.te=te
        self.F=F[te].astype(float)
        def inv(x):
            x=x.astype(float)
            return np.linalg.pinv(x.T@x,rcond=1e-8)@x.T
        self.a=inv(B[tr]);self.b=inv(F[tr])
    def fit(self,Y,both=False):
        beta=self.a@Y[self.tr]
        z=Y[self.tr]-self.B[self.tr]@beta
        sd=np.maximum(1e-7,z.std(0))
        obs=(Y[self.te]-self.B[self.te]@beta)/sd
        pred=self.F@((self.b@z)/sd)
        return (pred,obs,Y[self.te]/sd) if both else (pred,obs)

def blind_pc(A,sizes,train):
    """PC1 in random bins of the original sizes. No exposure profile enters PCA."""
    pos=0; scores=[]
    for n in sizes:
        v=A[:,pos:pos+n]
        b=v[train].astype(float)
        b-=b.mean(0)
        _,U=np.linalg.eigh(b.T@b)
        scores.append(v@U[:,-1])
        pos+=n
    return np.column_stack(scores)

def pair_sets(d,u,idx,seed):
    yield 'total',pairs(d,u,idx,seed)
    for tag,lock in [('nicotine',[2]),('nonHDL',[5]),('nicotine_nonHDL',[2,5]),
                     ('physiology',[4,5,6,7]),('physiology_nicotine',[2,4,5,6,7])]:
        yield tag,pairs(d,u,idx,seed,lock)
    if 'never_smoker' in d:
        j=np.flatnonzero(d.never_smoker.to_numpy()[idx])
        yield 'never_smokers',j[pairs(d,u,idx[j],seed)]

def evaluate(d,u,rows,bank,seed):
    code=d.role_code.to_numpy()[rows];tr=code<300;te=code>=800
    if min(tr.sum(),te.sum())<50:return [],[]
    matches=list(pair_sets(d,u,rows[te],seed))
    result=[];contrasts=[]
    for task in ('composition','behaviour','behaviour_without_nicotine'):
        M=Decoder(*design(u,rows,tr,task),tr,te)
        fit={k:M.fit(v) for k,v in bank.items()}
        for tag,ij in matches:
            loc=rows[te][ij]
            identical=int(np.all(u['x'][loc[0]]==u['x'][loc[1]],axis=1).sum())
            obs={k:wins(*data,ij) for k,data in fit.items()}
            for k,z in obs.items():
                result.append(dict(task=task,match=tag,panel=k,identical=identical,**testwins(z)))
            for a,b in [('YS','NS'),('YS','YS_blind'),('both','met'),('both','prot'),
                        ('high_clean','high_raw'),('fixed_clean','fixed_raw'),
                        ('YS','omit_nicotine_module'),('YS','omit_lipid_module')]:
                if a in obs and b in obs:
                    contrasts.append(dict(task=task,match=tag,panel=a,reference=b,
                                          **difference(obs[a],obs[b])))
    return result,contrasts

def empirical(x,obs):
    return (1+np.count_nonzero(np.asarray(x)>=obs))/(len(x)+1)

def run_platform(layer,d,u,rows,x,names,panels,members,labels,signature,opts,out):
    """Fix the clinical matching, randomize membership, and measure dependency on modules."""
    code=d.role_code.to_numpy()[rows]
    take=(code<300)|(code>=800)
    ix=rows[take]
    tr=code[take]<300;te=~tr
    bank={k:v[take] for k,v in panels.items() if k in ('NS','YS','YS_blind','fixed_raw','fixed_clean','high_raw','high_clean')}
    ysm=members[members.panel.eq('YS')].copy()
    names_idx=pd.Index(names)
    groups=[ysm[ysm.module=='YS_'+str(i+1)] for i in range(opts.modules)]
    sizes=[len(g) for g in groups]
    assert min(sizes)>0
    chosen=names_idx.get_indexer(pd.concat(groups).feature)
    if min(chosen)<0:raise ValueError('unmapped guided member')
    ij=pairs(d,u,ix[te],opts.seed)
    if ij.shape[1]<20:
        emit(out,'availability',[dict(status='too_few_pairs',pairs=ij.shape[1])]);return
    with threadpool_limits(limits=max(1,min(3,opts.cores))):
        model=Decoder(*design(u,ix,tr,'composition'),tr,te)
        f,c,t=model.fit(bank['YS'],both=True)
        ref=wins(f,c,ij);unlinked=wins(f,t,ij)
        # The most nicotine/lipid-aligned module is chosen by discovery signatures only.
        ab=[]
        for key,tag in [('smoke','nicotine'),('nonhdl','lipid')]:
            if key not in labels:continue
            load=signature[:,list(labels).index(key)]
            alignment=[np.mean(abs(load[names_idx.get_indexer(g.feature)])) for g in groups]
            drop=int(np.argmax(alignment))
            bank['omit_'+tag+'_module']=np.delete(bank['YS'],drop,axis=1)
        for i,g in enumerate(groups):
            minus=wins(*model.fit(np.delete(bank['YS'],i,axis=1)),ij)
            ab.append(dict(module='YS_'+str(i+1),features='|'.join(g.feature),full=ref.mean(),
                           reduced=minus.mean(),**difference(ref,minus)))
        emit(out,'module_drop',ab)
        tube(d,u,ix,bank,opts,out)
        result,contrasts=evaluate(d,u,ix,bank,opts.seed)
        emit(out,'strata',result);emit(out,'paired',contrasts)
        rng=np.random.default_rng(opts.seed+41)
        count=opts.null_draws if opts.null_draws is not None else (100 if opts.endpoint['trait']=='cvd_cad' else 20)
        raw=x[:,chosen][take].astype(float)
        draws=[];summary=[]
        for kind in ('same_markers','assay_pool'):
            for draw in range(count):
                if kind=='same_markers':A=raw[:,rng.permutation(len(chosen))]
                else:A=x[:,rng.choice(len(names),len(chosen),replace=False)][take]
                z=blind_pc(A,sizes,tr)
                f,c,t=model.fit(z,both=True)
                for target,z0,reference in [('tube',t,unlinked),('owner_adjusted',c,ref)]:
                    draws.append(dict(null=kind,target=target,draw=draw+1,accuracy=wins(f,z0,ij).mean(),
                                      observed=reference.mean(),pairs=len(ref)))
            for target,reference in [('tube',unlinked),('owner_adjusted',ref)]:
                dist=np.array([r['accuracy'] for r in draws if r['null']==kind and r['target']==target])
                if len(dist):
                    summary.append(dict(null=kind,target=target,draws=len(dist),observed=reference.mean(),mean=dist.mean(),
                        q025=np.quantile(dist,.025),q975=np.quantile(dist,.975),gap=reference.mean()-dist.mean(),
                        empirical_upper_tail=empirical(dist,reference.mean()),pairs=len(ref)))
        emit(out,'random_draws',draws);emit(out,'random',summary)
        if layer!='prot':return
        # Conditional, fixed-loading ablation. Do not reorient modules or re-rank members on test.
        W=np.zeros((len(chosen),len(groups)))
        pos=0
        for j,g in enumerate(groups):
            W[pos:pos+len(g),j]=g.loading.to_numpy();pos+=len(g)
        reconstructed=raw@W
        if np.max(abs((reconstructed-bank['YS'])-(reconstructed-bank['YS']).mean(0)))>1e-4:
            raise ValueError('guided loading reconstruction failed')
        genes=np.array([symbol(k) for k in names[chosen]])
        # Refit only the linear decoding map for each deleted set.
        def without(mask):
            z=reconstructed-raw[:,mask]@W[mask]
            return wins(*model.fit(z),ij)
        rows1=[]
        for j,gene in enumerate(genes):
            reduced=without(np.arange(len(genes))==j)
            rows1.append(dict(protein=gene,full=ref.mean(),reduced=reduced.mean(),**difference(ref,reduced)))
        emit(out,'protein_drop',rows1)
        # Predefined candidate clusters plus every distinct Reactome overlap (2–15 members).
        groupsets={}
        for title,subset in [('nicotine_candidates',{'CXCL17','WFDC2','LAMP3'}),
                 ('stress_candidates',{'NFASC','GDF15','PLXNB2','LGALS4','IGSF9'}),
                 ('lipid_candidates',{'LDLR','TFPI','PROC','LCAT','CCN1'})]:
            m=tuple(np.flatnonzero(np.isin(genes,list(subset))))
            if m:groupsets.setdefault(m,[]).append(title)
        for code,title,subset in gmt(opts.pathways):
            m=tuple(i for i,k in enumerate(genes) if k in subset)
            if 2<=len(m)<=15:groupsets.setdefault(m,[]).append(code+' '+title)
        deletion=[]
        for group,terms in groupsets.items():
            mask=np.isin(np.arange(len(genes)),group)
            reduced=without(mask)
            deletion.append(dict(sets=' | '.join(terms),proteins='|'.join(genes[mask]),size=len(group),
                            full=ref.mean(),reduced=reduced.mean(),**difference(ref,reduced)))
        emit(out,'pathway_drop',deletion)
        emit(out,'availability',[dict(status='ok',pairs=len(ref),markers=len(genes),draws=count)])

def paired_assays(d,u,store,out,opts):
    seed=opts.seed
    if not {'prot','met'}<=set(store):return
    (ip,P),(im,M)=store['prot'],store['met']
    idx,a,b=np.intersect1d(ip,im,return_indices=True)
    if len(idx)<100:return
    p,m=P['YS'][a],M['YS'][b]
    bank=dict(prot=p,met=m,both=np.column_stack([p,m]))
    bank["both_NS"]=np.column_stack([P["NS"][a],M["NS"][b]])
    tube(d,u,idx,bank,opts,out,"joint_tube")
    results,contrasts=evaluate(d,u,idx,bank,seed)
    emit(out,'joint',results);emit(out,'joint_paired',contrasts)

def stability(d,u,rows,x,names,original,members,opts,out):
    """Repeat marker selection and clustering on disjoint families without test labels.
    Fixed first-stage assay QC and scaling. Align module numbers by marker overlap only.
    """
    from c4_connect import molecular_pillars,screen,panels,cluster
    from scipy.optimize import linear_sum_assignment
    from sklearn.metrics import adjusted_rand_score
    role=d.role_code.to_numpy()[rows]
    rep=(role>=300)&(role<600);test=role>=800
    subj=d.iloc[rows]
    first=~subj.group.duplicated().to_numpy()
    left=rep&first&(role<450);right=rep&first&(role>=450)
    def skip(s):emit(out,'stability',[dict(status=s,n_repeat=int(rep.sum()))])
    if min(left.sum(),right.sum(),test.sum())<100:return skip('few_families')
    z,labels,full=molecular_pillars(u,rows,rep)
    basic=np.column_stack([np.ones(len(rows)),u['c'][rows]])
    a,b,q=screen(x,z,labels,basic,full,left,right)
    sets,avail,load,*_=panels(x,z,labels,a,b,q,rep,opts.modules,opts.budget,opts.seed)
    if 'YS' not in sets:return skip('insufficient_repeat_links')
    try:
        new,mem=cluster(x,sets['YS'],avail,'YS',load,(a+b).T*.5,rep,opts.modules,opts.seed,names)
    except ValueError as e:
        if 'Degenerate proxy' in str(e):return skip('degenerate_repeat')
        raise
    old=members[members.panel.eq('YS')].set_index('feature').module
    nxt=pd.DataFrame(mem).set_index('feature').module
    shared=old.index.intersection(nxt.index)
    union=old.index.union(nxt.index)
    ari=adjusted_rand_score(old.loc[shared],nxt.loc[shared]) if len(shared)>=3 else np.nan
    k=opts.modules
    overlap=np.zeros((k,k))
    for j in range(k):
        g=set(old.index[old==f'YS_{j+1}'])
        for l in range(k):
            h=set(nxt.index[nxt==f'YS_{l+1}'])
            overlap[j,l]=len(g&h)/len(g|h)
    links=[]
    for j,l in zip(*linear_sum_assignment(-overlap)):
        corr=np.corrcoef(original[test,j],new[test,l])[0,1]
        links.append(dict(original=j+1,repeat=l+1,jaccard=overlap[j,l],test_abs_r=abs(corr)))
    emit(out,'correspondence',links)
    ij=pairs(d,u,rows[test],opts.seed)
    if ij.shape[1]<20:return skip('few_pairs')
    ma=Decoder(*design(u,rows,role<300,'composition'),role<300,test)
    mb=Decoder(*design(u,rows,rep,'composition'),rep,test)
    r=wins(*ma.fit(original),ij);s=wins(*mb.fit(new),ij)
    emit(out,'stability',[dict(n_repeat=rep.sum(),a=len(old),b=len(nxt),common=len(shared),
          selection_jaccard=len(shared)/len(union),shared_ARI=ari,original=r.mean(),repeat=s.mean(),
          **difference(s,r))])
    emit(out,'selection',[dict(feature=v,original=old.get(v,''),repeat=nxt.get(v,'')) for v in sorted(union)])

def tube(d,u,rows,bank,opts,out,name='tube'):
    """Stricter target. The lab side is frozen WITHOUT a test owner's covariates.

    Discovery nuisance regression and component map are kept identical to the
    residual task. At test time the unlinked measured targets are merely divided
    by a fixed scale. A common pair centring would cancel in their difference.
    """
    codes=d.role_code.to_numpy()[rows]
    tr=codes<300;te=codes>=800
    if min(tr.sum(),te.sum())<50:return
    matches=list(pair_sets(d,u,rows[te],opts.seed))
    # At fixed total the only differences in these predictions are from components.
    entries=[];effects=[]
    for task in ('composition','behaviour','behaviour_without_nicotine'):
        B,F=design(u,rows,tr,task)
        model=Decoder(B,F,tr,te)
        for_match={}
        for panel,Z in bank.items():
            if panel not in ('NS','YS','YS_blind','prot','met','both','both_NS'):continue
            beta=model.a@Z[tr]
            residual=Z[tr]-B[tr]@beta
            sd=np.maximum(residual.std(0),1e-7)
            predicted=model.F@((model.b@residual)/sd)
            target=Z[te]/sd
            corrected=target-B[te]@beta/sd
            if not np.isfinite(predicted).all() or not np.isfinite(target).all():raise ValueError('non-finite assignment')
            for_match[panel]=(predicted,target,corrected)
        for lock,ij in matches:
            raw={}
            for panel,(f,z,c) in for_match.items():
                w=wins(f,z,ij)
                # Negative control swaps one half of the pairs using a fixed fair coin.
                flip=np.random.default_rng(opts.seed+174).choice([-1.,1.],len(w))
                negative=.5+flip*(w-.5)
                raw[panel]=w
                entries.append(dict(match=lock,task=task,panel=panel,
                     shuffled_mean=negative.mean() if len(w) else np.nan,**testwins(w)))
                effects.append(dict(match=lock,task=task,panel=panel,reference='owner_adjusted',
                                    **difference(w,wins(f,c,ij))))
            for a,b in [('YS','NS'),('YS','YS_blind'),('both','prot'),('both','met'),('both','both_NS')]:
                if a in raw and b in raw:
                    effects.append(dict(match=lock,task=task,panel=a,reference=b,**difference(raw[a],raw[b])))
    emit(out,name,entries);emit(out,name+'_paired',effects)
