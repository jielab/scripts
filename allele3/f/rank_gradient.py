"""Modern rank contrasts and dated, fixed-base trajectories. GRCh38. No network."""
import argparse, fcntl, hashlib, json, os, shutil, subprocess, sys, tempfile, gzip
from contextlib import ExitStack
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "0f"))
from allele_frequency import diploid_percent

from concurrent.futures import ThreadPoolExecutor
from types import SimpleNamespace
import numpy as np
import pandas as pd
from scipy.stats import t
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt

HERE=Path(__file__).resolve().parent
CH=['chr'+str(i) for i in range(1,23)]
CO=['gnomad','allofus']
NAMES=['gnomAD','All of Us']
PAL=['#155685','#C24D1B']
TITLE='10,000 years of evolution shape the multiallelic spectrum and predicted effects'
VERSION='allele3-integrated-6.4'
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for x in iter(lambda:f.read(1<<20),b''):h.update(x)
    return h.hexdigest()
def tab(d,p):
    pd.DataFrame(d).to_csv(p,sep='\t',na_rep='NA',index=False,float_format='%.12g')
def source(path,name):
    return pd.read_table(path/name)
def correct(frame,col='p',out='q'):
    frame[out]=np.nan
    p=frame[col].dropna().sort_values()
    if len(p):
        v=len(p)*p.to_numpy()/np.arange(1,len(p)+1)
        frame.loc[p.index,out]=np.minimum.accumulate(v[::-1])[::-1].clip(0,1)
    return frame
def jk(theta,loo):
    v=np.array(loo,float)
    ans=dict(estimate=theta,se=np.nan,lo=np.nan,hi=np.nan,p=np.nan)
    if len(v)<3 or not np.isfinite(v).all() or not np.isfinite(theta):return ans
    se=np.std(v)*np.sqrt(len(v)-1)
    if not se>1e-13:return ans
    h=se*t.ppf(.975,len(v)-1)
    ans.update(se=se,lo=theta-h,hi=theta+h,p=2*t.sf(abs(theta)/se,len(v)-1))
    return ans
def summaries(d):
    # Both means and delete-one estimates use identical cell support and weights.
    g=d.loc[d.weight>0].set_index('chrom')
    if g.empty or g.index.has_duplicates:raise ValueError('Missing or duplicated block')
    w=g.weight.sum()
    r=g.right_sum.sum()/w
    l=g.left_sum.sum()/w
    est=g.numerator.sum()/w
    loo=(g.numerator.sum()-g.numerator)/(w-g.weight).replace(0,np.nan)
    frac=g.weight.max()/w
    core=jk(est,loo)
    status='ok' if len(g)>=15 and frac<=.25 and w>=1000 and np.isfinite(core['p']) else 'descriptive'
    if status!='ok':core['p']=np.nan
    row=dict(weight=w,chromosomes=len(g),max_chr_share=frac,negative_chr=int((g.numerator<0).sum()),
             left=l,right=r,no_chr6=loo.get('chr6',est),loo_min=loo.min(),loo_max=loo.max(),
             status=status,**core)
    if 'log_gap' in g:row['mean_log2_AF_gap']=g.log_gap.sum()/w
    return row,loo

def audit(path,dest):
    r=source(path,'rank_blocks.tsv')
    e=source(path,'rank_effects.tsv')
    s=source(path,'same_blocks.tsv')
    keys=['cohort','variant','design','contrast','measure']
    ix=e.set_index(keys)
    allrows=[];interactions=[]
    def qualify(d,meta):
        z,loo=summaries(d)
        if meta['measure']=='PHRED_ge10_pp' and meta['design']!='paired' and z['right']>0:
            gg=d.set_index('chrom')
            drop=100*(1-z['left']/z['right'])
            ratio=100*(1-(gg.left_sum.sum()-gg.left_sum)/(gg.right_sum.sum()-gg.right_sum).replace(0,np.nan))
            ci=jk(drop,ratio)
            z.update(relative_drop_pct=drop,drop_lo=ci['lo'],drop_hi=ci['hi'])
        allrows.append(dict(**meta,**z))
        return z,loo
    for tag,d in r.groupby(keys):
        if not np.allclose(d.left_sum-d.right_sum,d.numerator,atol=2e-5):raise ValueError('Mismatched matched sums')
        meta=dict(zip(keys,tag))
        z,_=qualify(d,meta)
        orig=ix.loc[tag]
        if int(z['weight'])!=int(orig.weight) or not np.isclose(z['estimate'],orig.estimate,atol=2e-8):
            raise ValueError('Source table mismatch '+str(tag))
    # AF >= 2^-10 and no_CpG select WHOLE matching cells. Never subtract shared_order,
    # which recomputes weights. Use matched sums and weights, not differences of means.
    for tag,sub in r.groupby(['cohort','design','contrast','measure']):
        meta=dict(zip(['cohort','design','contrast','measure'],tag))
        cols=['left_sum','right_sum','weight','numerator','log_gap']
        allg=sub[sub.variant=='all'].set_index('chrom')[cols]
        for which,other in [('AF_ge_1over1024','AF_lt_1over1024'),('no_CpG','CpG')]:
            hi=sub[sub.variant==which].set_index('chrom')[cols].reindex(allg.index,fill_value=0)
            if not hi.weight.sum():continue
            low=(allg-hi).reset_index()
            if (low.weight<0).any():raise ValueError('Inconsistent AF subsets')
            if not low.weight.sum():continue
            a,ai=summaries(hi.reset_index())
            b,bi=qualify(low,dict(variant=other,**meta))
            good=ai.index.intersection(bi.index)
            if len(good)!=len(allg):continue
            test=jk(a['estimate']-b['estimate'],ai.loc[good]-bi.loc[good])
            if a['status']!='ok' or b['status']!='ok':test['p']=np.nan
            interactions.append(dict(**meta,first=which,second=other,n_chr=len(good),
                   more_negative_chr=int(((hi.numerator/hi.weight)<(low.set_index('chrom').numerator/low.set_index('chrom').weight)).sum()),
                   first_gap=a['estimate'],second_gap=b['estimate'],**test))
    for (co,rb,v,m),g in s.groupby(['cohort','ratio_bin','variant','measure']):
        qualify(g,dict(cohort=co,variant=v,design='paired',contrast=rb,measure=m))
    d=pd.DataFrame(allrows)
    j=correct(pd.DataFrame(interactions))
    tab(d,dest/'CurrentEstimates.tsv');tab(j,dest/'CurrentInteractions.tsv')
    tab(r[(r.design=='k2') & (r.measure.isin(['PHRED','PHRED_ge10_pp']))],dest/'CurrentBlocks.tsv')
    return d,j

def style():
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.right':False,
      'axes.spines.top':False,'axes.spines.left':False,'axes.edgecolor':'#B1BFC9','xtick.color':'#3D5261',
      'ytick.color':'#3D5261','axes.labelcolor':'#304757','text.color':'#162F43','savefig.facecolor':'white',
      'axes.titlelocation':'left','axes.titleweight':'bold','axes.titlesize':12})
def savefig(fig,file):
    if file.suffix!='.png':raise ValueError('PNG only')
    fig.savefig(file,dpi=220,facecolor='white')
    plt.close(fig)

def collect_blocks(blocks):
    keys=['cohort','design','stratum','contrast','measure']
    out=[]
    for tag,z in blocks.groupby(keys):
        r,loo=summaries(z)
        if tag[1]=='paired':
            # Within-position comparisons standardize the two opposite allele orders.
            r.update(order1_mean=r.pop('left'),order0_mean=r.pop('right'))
        elif tag[-1] in ('ge10_pct','ge20_pct') and r['right']>0 and tag[3]!='upper_gap_minus_lower_gap':
            r['relative_drop_pct']=100*(1-r['left']/r['right'])
        out.append(dict(zip(keys,tag),**r))
    a=pd.DataFrame(out)
    if a.empty:raise ValueError('No common rank support')
    return correct(a)

def check_legacy(new,old,partial):
    # Direct check on unmasked published K2 contrasts using the same 22 chromosomes.
    result=[]
    for co in CO:
        for m,key in [('PHRED','PHRED'),('ge10_pct','PHRED_ge10_pp'),('SPLICE_abs','splice_abs')]:
            n=new[(new.cohort==co)&(new.design=='published')&(new.measure==m)&(new.stratum=='all')]
            v=old[(old.cohort==co)&(old.design=='k2')&(old.measure==key)&(old.variant=='all')]
            ok=len(n)==1 and len(v)==1
            actual=n.iloc[0] if len(n) else None
            expected=v.iloc[0] if len(v) else None
            matched=ok and actual.weight==expected.weight and abs(actual.estimate-expected.estimate)<2e-7
            result.append(dict(cohort=co,measure=m,previous=expected.estimate if expected is not None else np.nan,
                   recomputed=actual.estimate if actual is not None else np.nan,
                   old_weight=expected.weight if expected is not None else np.nan,
                   new_weight=actual.weight if actual is not None else np.nan,
                   status='subset' if partial else 'unavailable' if not ok else 'verified' if matched else 'changed'))
    return pd.DataFrame(result)


def source_summary(path,dest):
    census=source(path,'spectrum_qc.tsv')
    census=census[census.chrom.isin(CH)].groupby('metric').value.sum()
    g=source(path,'turnover_loci.tsv')
    if g.duplicated(['chrom','pos']).any():raise ValueError('Duplicate dated coordinates')
    if not np.allclose(g.early_gap_pp-g.recent_gap_pp,g.swing_pp,atol=1e-6):raise ValueError('Gap sign changed')
    if not ((g.AF1>g.AF2)&(g.AF2>0)).all():raise ValueError('Not a fixed, positive ALT order')
    pc=source(path,'turnover_pc_balance.tsv')
    w=source(path,'turnover_pca.tsv')
    info={k:int(census[k]) for k in ['atlas_SNV_positions','complete_triads','potential_substitutions','finite_PHRED']}
    info.update(HQ_pairs=len(g),primary=int((g.local_order==1).sum()),representation=g.representation.value_counts().to_dict(),
      dated_n={r.period:int(r.n) for r in w[w.region.eq('all')].itertuples() if r.period in ['oldest','early','middle','recent']},
      matched_max_PC_SMD=float(pc.loc[pc.design=='matched','standardized_difference'].abs().max()))
    tests=[]
    for label,y in [('primary',g[g.local_order==1]),('all_HQ',g)]:
        for excl,x in [('all',y),('no_chr6',y[y.chrom!='chr6']),('no_MHC',y[~(y.chrom.eq('chr6')&y.pos.between(25000000,35000000))])]:
            for col in ['swing_pp','PC10_swing_pp','swing_raw_pp','supported_swing_pp']:
                z=x.dropna(subset=[col]);b=z.groupby('chrom')[col].agg(['sum','count'])
                effect=-z[col].mean()
                ci=jk(effect,-(b['sum'].sum()-b['sum'])/(b['count'].sum()-b['count']))
                tests.append(dict(panel=label,filter=excl,method=col,n=len(z),unit='recent minus early ALT2-ALT1 gap in pp',**ci))
    tab(tests,dest/'CurrentTime.tsv')
    (dest/'CurrentCoverage.json').write_text(json.dumps(info,indent=2)+'\n')
    return g

def atlas_paths(src,co,chs):
    root=src/co
    m=next((root/f/'manifest.json' for f in ['metadata','qc',''] if (root/f/'manifest.json').is_file()),None)
    if not m:raise FileNotFoundError('Missing step 3 manifest for '+str(root))
    x=json.loads(m.read_text())
    if (x['status'],x['build'],x['target'])!=('complete','GRCh38',co) or 'ALL' not in x['populations']:
        raise ValueError('Require complete GRCh38 ALL summary: '+str(m))
    result={}
    for r in x['shards']:
        c=r['chrom']
        if c not in chs:continue
        if c in result:raise ValueError('Duplicate shard for '+c)
        p=Path(r['file'])
        result[c]=next((s.resolve() for s in [root/'shards'/p.name,root/p,root/p.name] if s.is_file()),None)
    if not all(result.get(c) for c in chs):raise FileNotFoundError('Check autosomes under '+str(root))
    return result

def prepare_masks(a,tmp):
    files=set(p.resolve() for p in a.exclude_bed)
    missing=[]
    if a.masks=='auto':
        for k in ['ALLELE_LOW_MAPPABILITY_BED','ALLELE_REPEAT_MASK_BED']:
            if os.getenv(k) and Path(os.environ[k]).is_file():files.add(Path(os.environ[k]).resolve())
            else:missing.append(k)
    if missing:print('Unavailable optional masks:',missing,flush=True)
    counts={}
    with ExitStack() as stack:
        out={c:stack.enter_context((tmp/(c+'.bed')).open('w')) for c in a.chrs}
        for p in sorted(files):
            n=0;op=gzip.open if p.suffix in ('.gz','.bgz') else open
            with op(p,'rt') as f:
                for l in f:
                    if not l.strip() or l.startswith(('#','track ','browser ')):continue
                    row=l.split()
                    if row[0] in ['chromosome','chrom','bin']:continue
                    if len(row)>=4 and row[0].isdigit() and row[1].startswith('chr'):row=row[1:]
                    c='chr'+row[0].removeprefix('chr')
                    if c not in out:continue
                    left,right=map(int,row[1:3])
                    if not 0<=left<right:raise ValueError('Invalid BED '+str(p))
                    out[c].write(f'{left}\t{right}\n');n+=1
            if not n and a.chrs==CH:raise ValueError('No autosomal intervals in '+str(p))
            counts[str(p)]=n
    return dict(bed=counts,missing=missing,mode=a.masks,fixed_exclusion='chr6 25000000-35000000 1-based')

def compile_gradient(src, exe):
    subprocess.run([
        "bash", str(HERE.parents[1] / "0f/0os.sh"), "--zlib-cxx",
        os.environ.get("CXX") or "g++", "-std=c++17", "-O3", str(src), "-o", str(exe),
    ], check=True)


def scan(a,loc,info,dest_folder):
    cache=a.root/'main/rank_gradient';cache.mkdir(exist_ok=True,parents=True)
    mats=[atlas_paths(a.scan_root,co,a.chrs) for co in CO]
    if not a.atlas:raise ValueError('Missing --atlas / ALLELE_ATLAS_DIR')
    exe=cache/'gradient'
    src=HERE/'rank_gradient.cpp'
    code=sha(src)+sha(HERE/'allele3_context.hpp')+sha(HERE.parents[1]/'0f/allele_frequency.hpp')
    compile_gradient(src,exe)
    from history import prepare_index,regions,reich,matched_tests,history
    info['masks']=prepare_masks(a,cache)
    info['regions']=regions(a,cache)
    index=prepare_index(a,exe,cache,info)
    if index:
        reich(a,index,dest_folder,info)
    else:tab([dict(status='disabled_or_missing_ancient_input')],dest_folder/'ReichStatus.tsv')
    for c in a.chrs:
        local=cache/(c+'.hq')
        if index:shutil.copyfile(index/local.name,local)
        else:local.write_text('')
    def stamp(p):
        st=p.stat()
        return [str(p.resolve()),st.st_size,st.st_mtime_ns]
    def work(c):
        dest=cache/c;dest.mkdir(exist_ok=True)
        v=next((p for stem in [c,c[3:]] for suffix in ['.vcf.bgz','.vcf.gz','.vcf'] if (p:=a.atlas/(stem+suffix)).is_file()),None)
        if not v:raise FileNotFoundError('No merged VCF for '+c)
        files=[m[c] for m in mats]+[v]
        dated=cache/(c+'.positions')
        dated.write_text(''.join(f'{p}\n' for p in sorted(loc.loc[loc.chrom==c,'pos'])))
        bed=cache/(c+'.bed')
        inputs=dict(code=code,shards=[stamp(p) for p in files],bed=sha(bed),targets=sha(dated),regions=sha(cache/(c+'.reg')),markers=sha(cache/(c+'.hq')))
        names=['blocks.tsv','qc.tsv','dated.tsv','context.tsv','history.tsv','gnomad.tsv','allofus.tsv']
        receipt=dest/'complete.json'
        if receipt.is_file() and not a.refresh:
            meta=json.loads(receipt.read_text())
            if meta['inputs']==inputs and all((dest/n).is_file() and sha(dest/n)==meta['hash'][n] for n in names):
                print('Reusing',c,flush=True)
                return inputs
        print('Scanning',c,flush=True)
        with tempfile.TemporaryDirectory(dir=cache) as w:
            subprocess.run([str(exe),c,*map(str,files),str(bed),str(dated),w,str(cache)],check=True)
            if [stamp(p) for p in files]!=inputs['shards']:raise RuntimeError('Input changed on '+c)
            receipt.unlink(missing_ok=True)
            h={n:sha(Path(w)/n) for n in names}
            for n in names:os.replace(Path(w)/n,dest/n)
            f=Path(w)/'complete.json';f.write_text(json.dumps(dict(inputs=inputs,hash=h),indent=2))
            os.replace(f,receipt)
        print('Finished',c,flush=True)
        return inputs
    with ThreadPoolExecutor(max_workers=min(a.cores,len(a.chrs))) as workers:
        info['inputs']=dict(zip(a.chrs,workers.map(work,a.chrs)))
    def read(name):
        return pd.concat([pd.read_table(cache/c/name) for c in a.chrs],ignore_index=True)
    matched_tests(read('context.tsv'),dest_folder)
    if index:
        pieces=[]
        for c in a.chrs:
            obs=pd.read_table(cache/c/'history.tsv')
            if obs.empty:continue
            for co,pop in zip(CO,['NFE','EUR']):
                extra=pd.read_table(cache/c/(co+'.tsv')).rename(columns={'AF':pop+'_AF','rank':pop+'_rank'})
                obs=obs.merge(extra,on=['pos','ref','base'],how='left',validate='one_to_one')
            pieces.append(obs)
        history(a,pd.concat(pieces,ignore_index=True) if pieces else pd.DataFrame(),dest_folder,info)
    return read('blocks.tsv'),read('qc.tsv'),read('dated.tsv')

def join_scores(loci,scores):
    """Read the exact GRCh38 base, never the position of an ALT in the VCF array."""
    key=['chrom','pos']
    if scores.duplicated(key+['base']).any() or loci.duplicated(key).any():raise ValueError('Duplicate dated input')
    if len(scores) and not scores.groupby(key)[['ref','context','masked']].nunique().eq(1).all().all():
        raise ValueError('Inconsistent Atlas fields')
    s=scores[key+['ref','context','masked']].drop_duplicates()
    joint=loci.merge(s,on=key,how='left',suffixes=['','_atlas'],validate='1:1')
    joint['matched_ref']=joint.ref.eq(joint.ref_atlas)
    for i in [1,2]:
        z=scores[key+['base','PHRED','splice_abs','raw']].rename(columns={'base':f'ALT{i}',
            **{c:f'{c}{i}' for c in ['PHRED','splice_abs','raw']}})
        joint=joint.merge(z,on=key+[f'ALT{i}'],how='left',validate='1:1')
    joint['eligible']=joint.matched_ref & joint.masked.eq(0) & joint.PHRED1.notna() & joint.PHRED2.notna()
    joint['reason']=np.select([joint.ref_atlas.isna(),~joint.matched_ref,joint.masked.eq(1),~joint.eligible],
                          ['missing_triad','REF_mismatch','masked','missing_ALT_score'],'eligible')
    return joint

EPOCH=['oldest','early','middle','recent']
def epoch_weights(meta,pc,periods):
    """Weights at each time with the same region x technology masses. PC tilt within cells."""
    from scipy.optimize import minimize
    from scipy.special import softmax, logsumexp
    groups={}
    valid=np.isfinite(pc).all(axis=1)
    for i,(window,region,tech) in enumerate(meta):
        if not valid[i] or window not in periods or region in ('unknown','na','.') or tech=='unknown':continue
        groups.setdefault((region,tech),{w:[] for w in periods})[window].append(i)
    groups={k:g for k,g in groups.items() if min(map(len,g.values()))>=10}
    if not groups:return None,dict(status='no_common_strata',n_strata=0)
    mass=np.array([min(map(len,g.values())) for g in groups.values()],float);mass/=mass.sum()
    allids=[i for g in groups.values() for ids in g.values() for i in ids]
    sd=np.std(pc[allids],axis=0)
    if np.any(sd<1e-12):return None,dict(status='zero_PC_variation',n_strata=len(groups))
    x=(pc-pc[allids].mean(0))/sd
    target=sum(p*np.mean([x[ids].mean(0) for ids in g.values()],axis=0) for p,g in zip(mass,groups.values()))
    wmat=[];ok=True
    for window in periods:
        cells=[g[window] for g in groups.values()]
        def fun(b,ret=False):
            vals=0.;grad=np.zeros(len(b));weights=np.zeros(len(pc))
            for w,ids in zip(mass,cells):
                b0=x[ids];u=b0@b;wt=w*softmax(u)
                vals+=w*logsumexp(u)
                grad+=wt@b0
                weights[ids]=wt
            if ret:return weights
            return vals-target@b+1e-4*b@b,grad-target+2e-4*b
        fit=minimize(fun,np.zeros(pc.shape[1]),jac=True,method='L-BFGS-B',options={'maxiter':500,'gtol':1e-8})
        ok=ok and fit.success
        wmat.append(fun(fit.x,True))
    wmat=np.array(wmat)
    means=wmat[:,allids]@x[allids]
    smd=float(np.max(np.ptp(means,axis=0)));ess=1/np.sum(wmat**2,axis=1)
    regions=len(set(k[0] for k in groups))
    passed=ok and smd<=.10 and min(ess)>=50 and regions>=2 and wmat.max()<=.05
    stats=dict(status='balanced' if passed else 'balance_failed',n_strata=len(groups),regions=regions,
            max_abs_pairwise_PC_SMD=smd,largest_weight=wmat.max(),optimizer_ok=ok,
            **{'n_'+w:int((v>0).sum()) for w,v in zip(periods,wmat)},
            **{'ess_'+w:k for w,k in zip(periods,ess)})
    return (wmat if passed else None),stats

def ancient_profiles(z,mode,dest):
    """Re-use the repository's reciprocal build map and allele-specific PGEN plans.
    The old, unadjusted gaps are a mandatory validation check on sample and base identity.
    """
    fields=['PCA3D_PGEN_PREFIX','ALLELE_METADATA','PCA3D_HQ_VARIANTS','ALLELE_COORDINATES','PCA3D_REUSE_BASIS',
            'ALLELE_FASTA','ALLELE_FASTA37','ALLELE_CHAIN38TO37','ALLELE_CHAIN37TO38']
    env=os.environ
    missing=[k for k in fields if not env.get(k) or not Path(env[k]+('.pgen' if k==fields[0] else '')).exists()]
    if mode=='off' or missing or z.empty:
        if mode=='required' and (missing or z.empty):raise FileNotFoundError('No eligible pairs or missing '+','.join(missing))
        tab([dict(status='disabled' if mode=='off' else 'missing_inputs',missing=','.join(missing))],dest/'TimeSupport.tsv')
        return {}
    import chronology as ct
    import allele_measurement as am
    from pca import frame_read_scores,frame_current_identity
    prefix=env[fields[0]];path=env[fields[1]]
    samples,_=ct.allele_load_samples(path,prefix+'.psam',1000,10000)
    people,_=ct.joint_sample_cells(samples,SimpleNamespace())
    coords,_,receipt=frame_read_scores(env['ALLELE_COORDINATES'],10,basis_dir=env['PCA3D_REUSE_BASIS'])
    if frame_current_identity(path,receipt.get('metadata_recorded'))['metadata_verification']!='verified':
        raise ValueError('PC / sample metadata not verified')
    ids=[];meta=[];pcs=[]
    for i,s in enumerate(people):
        if s.get('age_scope')!='primary_ancient' or not s['formal'] or not 0<=s['age_bp']<=10000:continue
        age=s['age_bp'];ids.append(i)
        window='oldest' if age>=8000 else 'early' if age>=5000 else 'middle' if age>=2000 else 'recent'
        meta.append((window,s['region'],am.stats_technology(s)))
        v=np.asarray(coords.get(s['sample_id'],[]),float).ravel()
        pcs.append(v[:10] if len(v)>=10 else np.full(10,np.nan))
    if not ids:raise RuntimeError('No dated individuals')
    weights={};support=[]
    for name,periods in [('PC_10k',EPOCH),('PC_8k',EPOCH[1:])]:
        mat,result=epoch_weights(meta,np.array(pcs),periods)
        support.append(dict(design=name,**result))
        if mat is not None:weights[name]=(periods,mat)
    tab(support,dest/'TimeSupport.tsv')
    if not weights:
        print('No balanced time design. Suppressing PC-standardized profiles.',flush=True)
    targets=[]
    for row in z.itertuples():
        c=row.chrom.removeprefix('chr')
        targets.append(dict(chrom=c,pos=int(row.pos),ref=row.ref,alts=row.ALT1+','+row.ALT2,
            site_id=f'{c}:{row.pos}:{row.ref}',primary_alt=row.ALT1,secondary_alt=row.ALT2,
            family='turnover',group='case',partition=str(row.shared)))
    with ct.GenomeMapper(*(env[k] for k in fields[5:])) as mapper:
        mapped=ct.map_targets(targets,mapper)
    pvar=am.panel_pvar(prefix)
    panel=ct.index_panel(mapped,pvar,env['PCA3D_HQ_VARIANTS'])
    _,entries=ct.allele_catalog_contrasts(mapped,panel)
    plans={(e['site_id'],e['role']):e for e in entries if 'measurement_plan' in e}
    todo=[]
    for idx,target in enumerate(targets):
        pair=[plans[(target['site_id'],key)] for key in ['primary','secondary']]
        if pair[0]['allele']!=target['primary_alt'] or pair[1]['allele']!=target['secondary_alt']:raise ValueError('Allele swap')
        if pair[0]['pvar_index']==pair[1]['pvar_index'] and pair[0]['allele_idx']==pair[1]['allele_idx']:raise ValueError('Duplicate allele')
        todo.append((min(x['pvar_index'] for x in pair),idx,pair))
    unadj=np.array([[s[0]==p for s in meta] for p in EPOCH],float)
    if unadj.sum(1).min()==0:raise ValueError('Empty unadjusted epoch')
    unadj/=unadj.sum(1)[:,None]
    frozen=z[[p+'_unadjusted_pp' for p in EPOCH]].to_numpy()
    values={name:np.zeros((len(z),len(p))) for name,(p,_) in weights.items()}
    with am.open_pgen_with_pvar(prefix+'.pgen',pvar,len(samples)) as reader:
        for _,idx,pair in sorted(todo):
            x,y=[np.array(am.read_counted_dosage(reader,b['measurement_plan'],len(samples)),float)[ids] for b in pair]
            if not ((x>=0)&(y>=0)&(x+y<=2)).all():raise ValueError('Incompatible calls in frozen panel')
            gap=diploid_percent(y)-diploid_percent(x)
            if not np.allclose(unadj@gap,frozen[idx],atol=1e-6,rtol=1e-7):
                raise ValueError('Frozen frequency gaps do not reproduce. Check PGEN, dates and strand orientation.')
            for name,(_,w) in weights.items():values[name][idx]=w@gap
    tab([dict(status='verified',loci=len(z),ages=len(EPOCH),imputed_people=len(ids),scope='unadjusted_ALT2_minus_ALT1_by_epoch')],dest/'TimeReconciliation.tsv')
    return {name:dict(zip(weights[name][0],m.T)) for name,m in values.items()}

def temporal_tests(z,y,meta):
    """Fixed-base, rank-invariant higher-minus-lower contrast plus continuous score slope.
    Independent primary unit for uncertainty here is the chromosome. Not a test of selection.
    """
    rows=[]
    for label in ['PHRED','splice_abs','raw']:
        x=(z[label+'2']-z[label+'1']).to_numpy()
        OK=np.isfinite(y)&np.isfinite(x)
        ties=OK & np.isclose(x,0,rtol=0,atol=1e-12)
        mask=OK&~ties
        if mask.sum()<3:continue
        c=z.chrom.to_numpy()[mask]
        ids=np.unique(c)
        # Base labels in modern rank order, with a separate indicator for each ordered pair and REF.
        key=(z.ref+z.ALT1+z.ALT2).to_numpy()[mask]
        f1=np.log2(z.AF1.to_numpy()[mask]);f2=np.log2(z.AF2.to_numpy()[mask])
        a=x[mask];b=y[mask]
        adjust=np.column_stack([f1,f2,f1**2,f2**2,f1*f2])
        def stat(use):
            if use.sum()<2:return [np.nan]*3
            u=a[use];v=b[use];signed=np.mean(v*np.sign(u))
            slope=(u@v)/(u@u)
            _,j=np.unique(key[use],return_inverse=True)
            counts=np.bincount(j)
            arr=np.column_stack([u,v,adjust[use]])
            centered=arr-np.column_stack([np.bincount(j,weights=t)/counts for t in arr.T])[j]
            residual=centered[:,:2]-centered[:,2:]@np.linalg.lstsq(centered[:,2:],centered[:,:2],rcond=1e-10)[0]
            ar,br=residual.T
            if len(ar)<len(counts)+12 or ar@ar<1e-10*max(1.,u@u):return [signed,slope,np.nan]
            return [signed,slope,(ar@br)/(ar@ar)]
        full=stat(np.ones(len(c),bool))
        jack=[stat(c!=cc) for cc in ids]
        for j,title in enumerate(['change_high_minus_low_pp','slope_pp_per_score','conditional_slope_pp_per_score']):
            rep=[r[j] for r in jack];ci=jk(full[j],rep)
            share=pd.Series(c).value_counts(normalize=True).max()
            valid=(len(ids)>=15 and len(c)>=500 and share<=.25 and np.isfinite(ci['p']))
            if not valid or not meta['pc_balanced']:ci['p']=np.nan
            rows.append(dict(**meta,readout=label,estimand=title,sites=len(c),tied=int(ties.sum()),chromosomes=len(ids),
                max_chr_share=share,no_chr6=rep[list(ids).index('chr6')] if 'chr6' in ids else full[j],
                status=('nonestimable' if not np.isfinite(full[j]) else 'descriptive' if not valid or not meta['pc_balanced'] else 'balanced_exploratory'),**ci))
    return rows

def time_analysis(a,loci,scores,dest):
    z=join_scores(loci,scores)
    tab(z.groupby(['chrom','local_order','reason']).size().rename('sites').reset_index(),dest/'TimeJoin.tsv')
    z=z[z.eligible].copy().reset_index(drop=True)
    if z.empty:
        if a.ancient=='required':raise ValueError('No valid dated score joins')
        tab([dict(status='no_dates_or_no_join')],dest/'TimeSupport.tsv')
        return
    designs={'old_unadjusted':{w:z[w+'_unadjusted_pp'].to_numpy() for w in EPOCH},
             'region_technology':{w:z[w+'_gap_pp'].to_numpy() for w in EPOCH[1:]},
             'shotgun':{w:z['shotgun_'+w+'_pp'].to_numpy() for w in ['early','recent']},
             'previous_PC_matching':{w:z['PC10_'+w+'_pp'].to_numpy() for w in ['early','recent']}}
    designs.update(ancient_profiles(z,a.ancient,dest))
    out=[];curves=[]
    keep=['chrom','pos','ref','ALT1','ALT2','AF1','AF2','local_order','representation','context',
          'PHRED1','PHRED2','raw1','raw2','splice_abs1','splice_abs2']
    scoretable=z[keep].copy()
    for name,periods in designs.items():
        for w,vals in periods.items():scoretable[name+'_'+w]=vals
        for pop,mask in [('all_HQ',np.ones(len(z),bool)),('regional_order',z.local_order.to_numpy()==1)]:
            x=z[mask]
            if x.empty:continue
            pairs=[(next(iter(periods)),'recent')]
            if len(periods)>2:pairs+=list(zip(list(periods),list(periods)[1:]))
            for w,q in pairs:
                out.extend(temporal_tests(x,(periods[q]-periods[w])[mask],
                    dict(panel=pop,design=name,pc_balanced=name in ['PC_10k','PC_8k'],start=w,end=q)))
            dv=(x.PHRED2-x.PHRED1).to_numpy()
            for w,values in periods.items():
                y=np.sign(dv)*(values-periods[next(iter(periods))])[mask]
                y[np.isclose(dv,0,atol=1e-12)]=np.nan
                v=pd.DataFrame(dict(chrom=x.chrom.to_numpy(),y=y)).dropna()
                if v.empty:continue
                m=v.groupby('chrom').y.agg(['sum','count'])
                ci=jk(v.y.mean(),(v.y.sum()-m['sum'])/(len(v)-m['count']).replace(0,np.nan))
                curves.append(dict(panel=pop,design=name,epoch=w,n=len(v),**ci))
    tab(scoretable,dest/'TimeSites.tsv')
    if out:tab(correct(pd.DataFrame(out)),dest/'TimeTests.tsv')
    else:tab([dict(status='all_scores_missing_or_tied')],dest/'TimeTests.tsv')
    if not curves:return
    v=pd.DataFrame(curves);tab(v.drop(columns='p'),dest/'TimeCurves.tsv')

def publish(dest,work,info,prefix):
    files=sorted(work.iterdir())
    info['outputs']={f.name:sha(f) for f in files}
    receipt=work/(prefix+'Run.json')
    receipt.write_text(json.dumps(info,indent=2,ensure_ascii=False)+'\n')
    files.append(receipt)
    dest.mkdir(parents=True,exist_ok=True)
    for f in files:os.replace(f,dest/f.name)
    print('Complete',dest/receipt.name,flush=True)

def needs_rank(base):
    """Use validated tables when present. Recompute missing products from study inputs."""
    from storage import Folder, receipt
    src=base/'source'
    results=base/'results'
    if not receipt(src,'Source').is_file() or not receipt(results,'RankGradient').is_file():
        return True
    sm=Folder(src,'Source').meta
    rm=Folder(results,'RankGradient').meta
    if (rm['source_sha256']!=sm['source_sha256'] or rm['partial'] or not rm['baseline_verified']
            or set(rm['run_chromosomes'])!=set(CH)):
        raise ValueError('Incomplete or mismatched rank tables. Check inputs, then run ./allele3.sh rank,modern')
    return False

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=['audit','run','reich'])
    p.add_argument('--analysis-root',dest='root',type=Path,default=os.getenv('ALLELE_ANALYSIS_ROOT'))
    p.add_argument('--out',type=Path)
    p.add_argument('--source',type=Path,help='Validated snapshot directory')
    p.add_argument('--scan-root',type=Path,default=os.getenv('ALLELE_SUMMARY_STORE'))
    p.add_argument('--atlas',type=Path,default=os.getenv('ALLELE_ATLAS_DIR'))
    p.add_argument('--ancient',choices=['auto','off','required'],default='auto')
    p.add_argument('--cores',type=int,default=6)
    p.add_argument('--chroms',default='autosome')
    p.add_argument('--refresh',action='store_true')
    p.add_argument('--masks',choices=['auto','none'],default='auto')
    p.add_argument('--exclude-bed',action='append',type=Path,default=[])
    p.add_argument('--from-products',action='store_true',help='Collect validated module results before a full run')
    p.add_argument('--ensure-rank',action='store_true',help=argparse.SUPPRESS)
    a=p.parse_args()
    if a.root is None:p.error('Configure allele3.env or supply --analysis-root')
    a.root=a.root.resolve()
    if a.cores<1:p.error('Positive cores required')
    if a.from_products and (a.source or a.action!='run'):p.error('--from-products requires rank and excludes --source')
    if a.ensure_rank and (a.action!='reich' or a.out or a.source or a.chroms!='autosome'):
        p.error('Automatic rank preparation requires the default Reich paths and all autosomes')
    a.source=a.source or a.root/'main/rank_gradient/source'
    a.scan_root=a.scan_root or __import__('product_paths').defaults()['summary']
    parts=CH if a.chroms=='autosome' else ['chr'+x.removeprefix('chr') for x in a.chroms.split(',')]
    if len(parts)!=len(set(parts)) or not set(parts)<=set(CH):p.error('Use autosome or 21,22 etc.')
    a.chrs=[c for c in CH if c in parts]
    partial=a.partial=a.chrs!=CH
    if partial and a.from_products:p.error('Use all autosomes when collecting the study')
    if partial and a.action=='audit':p.error('audit uses the whole published table')
    base=a.root/'main/rank_gradient'
    base.mkdir(exist_ok=True,parents=True)
    with (base/'analysis.lock').open('a') as lock:
        try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError:sys.exit('Another rank job is using the same root')
        if a.ensure_rank and needs_rank(base):
            # Full rank includes Reich and architecture. Never run Reich twice.
            print('[allele3] Missing rank inputs. Building rank, Reich and architecture from main/ and prepared scans.',flush=True)
            a.action='run'
            a.from_products=True
            a.ancient='required'
        if not a.from_products and not (a.source/'SourceRun.json').is_file():
            p.error('Missing validated source tables. Run ./allele3.sh rank,modern from completed main/ products.')
        dest=a.out or (base/('subset_'+'_'.join(c[3:] for c in a.chrs)) if partial else base/('audit' if a.action=='audit' else 'results'))
        if partial and dest.resolve()==(a.root/'paper/main').resolve():p.error('Use a separate directory for partial runs')
        if a.action=='reich' and not a.out:dest=base/'reich'
        dest.mkdir(parents=True,exist_ok=True)
        with tempfile.TemporaryDirectory(dir=base,prefix='.inputs-') as tmp_inputs:
            if a.from_products:
                from analysis_inputs import freeze
                try:
                    freeze(a.root,Path(tmp_inputs))
                except (FileNotFoundError,ValueError,RuntimeError) as err:
                    raise RuntimeError(f'Cannot collect verified tables from main/. {err} Check prepared inputs and run ./allele3.sh run to complete missing modules.') from err
                a.source=Path(tmp_inputs)/'source'
            compute(a,partial,dest,base)


def compute(a,partial,dest,base):
    from storage import Folder, publish as save_folder
    info=dict(version=VERSION,working_title=TITLE,title_is_hypothesis=True,build='GRCh38',action=a.action,
              run_chromosomes=a.chrs,partial=partial,existing_tables_cover_22_autosomes=True,
              source=str(base/'source' if a.from_products else a.source.resolve()),
              source_sha256=Folder(a.source,'Source').meta['source_sha256'],
              code={f.name:sha(f) for f in [Path(__file__),HERE.parents[1]/'0f/allele_frequency.py',HERE.parents[1]/'0f/allele_frequency.hpp',HERE/'rank_gradient.cpp',HERE/'history.py',HERE/'analysis_inputs.py',HERE.parent/'config/akbari479_hg38.tsv',HERE.parent/'config/akbari_fig3.tsv',HERE.parent/'config/akbari_windows.tsv',HERE/'allele3_context.hpp',HERE.parent/'allele3.sh']},
              software=dict(python=sys.version,numpy=np.__version__,pandas=pd.__version__,matplotlib=matplotlib.__version__))
    with tempfile.TemporaryDirectory(dir=dest,prefix='.rank-') as tmp:
        w=Path(tmp)
        if a.action!="reich":
            prior,interaction=audit(a.source,w)
            loc=source_summary(a.source,w)
        from history import review,priorities,secondary,history_comparator
        if a.action!="reich":
            review(a.source,w,loc)
            secondary(a.source,w,loc)
            history_comparator(loc,w)
        prefix='RankAudit'
        if a.action=='reich':
            if partial:raise ValueError('The published controls require all autosomes')
            from history import prepare_index,reich
            exe=base/'gradient'
            compile_gradient(HERE/'rank_gradient.cpp',exe)
            a.ancient='required'
            idx=prepare_index(a,exe,base,info)
            reich(a,idx,w,info)
            if not (w/'ReichLD.tsv').is_file() or not (w/'ReichPairAudit.tsv').is_file():
                raise ValueError('No complete LD and paired audit. Check selection statistics and the 503 comparators.')
            prefix='ReichCheck'
        if a.action=='run':
            prefix='RankGradient'
            loc=loc[loc.chrom.isin(a.chrs)].reset_index(drop=True)
            blocks,qc,scores=scan(a,loc,info,w)
            tab(qc,w/'GradientQC.tsv')
            tab(blocks,w/'GradientBlocks.tsv')
            d=collect_blocks(blocks)
            tab(d,w/'GradientEstimates.tsv')
            check=check_legacy(d,prior,partial)
            tab(check,w/'Reconciliation.tsv')
            info['baseline_verified']=bool(check[check.measure=='PHRED'].status.eq('verified').all())
            if not partial and not info['baseline_verified']:
                if a.ancient=='required':
                    raise ValueError('Rank PHRED estimates do not match the study input. Existing rank results were preserved. Check the input scan and spectrum versions.')
                print('WARNING: current scan differs from published PHRED. Review Reconciliation.tsv before combining.',flush=True)
            time_analysis(a,loc,scores,w)
            if (w/'TimeSupport.tsv').exists():
                info['time_support']=pd.read_table(w/'TimeSupport.tsv').status.tolist()
                print('Time analysis:',info['time_support'],flush=True)
        if Folder(a.source,'Source').meta['source_sha256']!=info['source_sha256']:raise ValueError('SourceData changed during this run')
        if a.action!='reich':priorities(a.source,w,info)
        if prefix=='RankGradient' and not partial:
            if a.ancient=='required' and not all((w/name).is_file() for name in ['ReichLD.tsv','ReichPairAudit.tsv','AncientLaterBases.tsv.gz']):
                raise ValueError('Missing historical results for the full run. Check PGEN and selection summary inputs.')
            # The paired QC has its own receipt and can be updated independently.
            if 'ReichLD.tsv' in {p.name for p in w.iterdir()}:
                with tempfile.TemporaryDirectory(dir=dest,prefix='.qc-') as temp:
                    qc=Path(temp)
                    for path in w.glob('Reich*'):path.rename(qc/path.name)
                    publish(base/'reich',qc,{**info,'action':'reich'},'ReichCheck')
            if a.from_products:
                save_folder(a.source,base/'source','Source')
        publish(dest,w,info,prefix)
        if not partial and prefix in ('ReichCheck','RankGradient') and (base/'reich/ReichPairAudit.tsv').exists() and not a.out:
            from architecture import build
            build(base/'source' if a.from_products else a.source,base/'reich',a.root/'main/architecture')
if __name__=='__main__':
    sys.modules.setdefault('rank_gradient',sys.modules[__name__])
    main()
