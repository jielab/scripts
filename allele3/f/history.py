"""Summaries, local annotation controls and fixed-base history. No inferred zero for an unassayed base."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "0f"))
from allele_frequency import count_af, diploid_af, diploid_percent

from collections import defaultdict
import os, json, gzip, subprocess, tempfile
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from rank_gradient import source, tab, jk, correct, savefig, style, CO, PAL, NAMES, sha, CH

FAM=['ERV1','ERVK','ERVL','ERVL-MaLR']
def review(src,dest,g):
    counts=source(src,'S1_pca_counts.tsv').groupby('cohort').n_plotted.sum()
    # A composition check, not evidence of subject-by-subject identity.
    rows=[dict(analysis=k,published=n,current_pca=counts.get(c,0),difference=counts.get(c,0)-n) for k,c,n in [
        ('unrelated_ancient_single_variant','ancient',13936),('all_ancient','ancient',15836),
        ('modern_West_Eurasia','modern',6438)]]
    tab(rows,dest/'CurrentReich.tsv')
    w=[]
    for panel,x in [('primary',g[g.local_order==1]),('all_measured',g)]:
        for mask,y in [('all',x),('no_MHC',x[~(x.chrom.eq('chr6')&x.pos.between(25000000,35000000))]),
                       ('no_chr6',x[x.chrom.ne('chr6')])]:
            for band,z in [('all',y),('lt_0.001',y[y.AF2<.001]),('0.001_to_0.01',y[(y.AF2>=.001)&(y.AF2<.01)]),('ge_0.01',y[y.AF2>=.01])]:
                for base in ['ALT2','ALT1']:
                    a=z[[s+'_'+base+'_pct' for s in ['early','middle','recent']]].dropna().to_numpy()
                    lo,mid,hi=a.T
                    for f in [0,.1,1,2,5]:
                        w.append(dict(panel=panel,mask=mask,modern_AF2=band,base=base,cut_pp=f,n=len(a),
                            early_above=int((lo>f).sum()),all_periods_above=int((a.min(1)>f).sum()),
                            trough_both_arms_gt_cut=int((np.minimum(lo,hi)-mid>f).sum()),
                            peak_both_arms_gt_cut=int((mid-np.maximum(lo,hi)>f).sum()),
                            modern_AF2_ge_1pct=int((z.AF2>=.01).sum()),type='descriptive_imputed_region_and_technology_standardized'))
    tab(w,dest/'CurrentHistory.tsv')
    rs=[]
    for file,scope in [('T2_region_enrichment.tsv','original'),('T8_matched_cohort_enrichment.tsv','shared_AF_1e-4')]:
        v=source(src,file)
        v=v[(v.region.str.startswith('archaic:')|v.region.isin(FAM))&v.outcome.isin(['multi_ALT','two_ALT','three_ALT'])].copy()
        v['scope']=scope;rs.append(v)
    v=pd.concat(rs,ignore_index=True)
    tab(v,dest/'CurrentRegions.tsv')
    v=v[(v.sensitivity=='exclude_mask')&(v.outcome=='multi_ALT')&(v.scope=='shared_AF_1e-4')&v.region.isin(FAM)]
    style()
    f,ax=plt.subplots(1,2,figsize=(10,4.5),sharey=True)
    for j,pop in enumerate(['ALL','AFR']):
        ax[j].axvline(1,color='#627880',ls='--',lw=1.25)
        ax[j].set_title('Pooled samples' if not j else 'AFR stratum',fontweight='bold',fontsize=12,pad=11)
        for i,co in enumerate(CO):
            z=v[(v['target']==co)&(v.population==pop)].set_index('region').reindex(FAM)
            ax[j].errorbar(z.oe,np.arange(4)+.21*(i-.5),xerr=[z.oe-z.ci_low,z.ci_high-z.oe],fmt='o',capsize=3,
                 lw=1.8,color=PAL[i],label=NAMES[i],ms=6)
        ax[j].set(xticks=[.8,.9,1,1.1,1.2,1.3],xlim=(.77,1.31),yticks=range(4),yticklabels=FAM,ylim=(3.55,-.55))
        ax[j].grid(axis='x',alpha=.15)
        ax[j].set_xlabel('Observed / expected sites with ≥2 ALTs')
    f.legend(*ax[0].get_legend_handles_labels(),loc='lower center',ncol=2,frameon=False,bbox_to_anchor=(.5,.054))
    f.suptitle('Multi-ALT enrichment differs by endogenous retrovirus family',fontsize=15,fontweight='bold',y=.977)
    f.text(.5,.032,'Shared-site analysis  •  AF threshold 0.01%  •  Masked regions excluded  •  95% block intervals  •  Source: T8',ha='center',fontsize=9)
    f.subplots_adjust(left=.115,right=.984,bottom=.29,top=.79,wspace=.13)
    savefig(f,dest/'CurrentRegions.png')

def reg_rows(path,joined=False):
    op=gzip.open if path.suffix in {'.gz','.bgz'} else open
    col=3
    with op(path,'rt') as f:
        for line in f:
            if not line.strip() or line.startswith(('track ','browser ')):continue
            r=line.rstrip().split('\t')
            if line.startswith('#') or r[0].lower() in ('chrom','chromosome'):
                if 'family' in r:col=r.index('family')
                continue
            if not joined:
                label=r[4] if r[3] in ('erv_core','erv_related','ltr_other','non_ltr') else r[col]
                yield 'chr'+r[0].removeprefix('chr'),int(r[1]),int(r[2]),label.split('|')[0]
                continue
            if len(r)!=14:raise ValueError('Expected UCSC rmskJoined 14 fields')
            label=r[4].split('#')[-1].split('/')[-1]
            if label not in FAM:continue
            size=list(map(int,r[11].rstrip(',').split(',')))
            offset=list(map(int,r[12].rstrip(',').split(',')))
            if len(size)!=int(r[10]) or len(offset)!=len(size):raise ValueError('Corrupt repeat blocks')
            for n,q in zip(size,offset):
                if q!=-1 and n>0:
                    lo=int(r[2])+q
                    yield 'chr'+r[1].removeprefix('chr'),lo,lo+n,label

def regions(a,tmp):
    from contextlib import ExitStack
    counts=defaultdict(int);tracks={}
    with ExitStack() as st:
        out={c:st.enter_context((tmp/(c+'.reg')).open('w')) for c in a.chrs}
        def emit(c,l,r,i):
            if not 0<=l<r:raise ValueError('Expected GRCh38 BED0')
            if c in out:
                out[c].write(f'{l}\t{r}\t{i}\n')
                counts[c+':'+str(i)]+=1
        root=__import__('product_paths').defaults()['herv']
        candidates=[os.getenv('ALLELE_HERV_REFERENCE_BED'),root/'reference_herv.bed',root/'data/reference_herv.bed',root/'qc/archive/reference_herv.bed']
        bed=next((Path(p) for p in candidates if p and Path(p).is_file()),None)
        rpt=bed or Path(os.getenv('ALLELE_ERV_JOINED',''))
        tracks['ERV']='unavailable'
        if rpt.is_file():
            tracks['ERV']={'path':str(rpt),'sha256':sha(rpt),'aligned_blocks':bed is None}
            for c,l,r,lab in reg_rows(rpt,bed is None):
                if lab in FAM:emit(c,l,r,1+FAM.index(lab))
            if a.chrs==CH and not counts:raise ValueError('No recognised HERV labels')
        root=Path(os.getenv('ALLELE_ARCHAIC_CACHE',a.root/'main/archaic_overlap'))
        for i,co in enumerate(['1kg','ygb'],5):
            desc=root/co/'track.json';tracks[co]='unavailable'
            if not desc.is_file():continue
            meta=json.loads(desc.read_text())
            if meta.get('status')!='complete':continue
            if meta['coordinate']!='GRCh38 BED0' or meta['gu_cohort'].lower()!=co:raise ValueError('Tract identity/build')
            p=desc.parent/'annotations/archaic.bed'
            if not p.is_file():p=Path(meta['output'])
            tracks[co]=dict(path=str(p),sha256=sha(p),references=meta['references'],surveyed=meta['surveyed_chromosomes'])
            for c,l,r,lab in reg_rows(p):
                if not lab.startswith('archaic:') or c not in meta['surveyed_chromosomes']:raise ValueError('Unsurveyed chromosome or invalid tract')
                emit(c,l,r,i)
    return dict(tracks=tracks,intervals=dict(counts),coding='1-4 ERV1 ERVK ERVL MaLR, 5-6 union of IBDmix calls in 1kg and ygb separately')

def matched_tests(blocks,dest):
    tab(blocks,dest/'ContextBlocks.tsv')
    rows=[]
    for k,b in blocks.groupby(['design','comparison','measurement']):
        l,r,w=b.left_sum.sum(),b.right_sum.sum(),b.weight.sum()
        if w==0:continue
        # A single contributing chromosome leaves no denominator when omitted.
        # Keep its estimate and report unavailable uncertainty even for object dtypes.
        remaining=(w-b.weight).to_numpy(dtype=float)
        numerator=((l-r)-(b.left_sum-b.right_sum)).to_numpy(dtype=float)
        loo=np.divide(numerator,remaining,out=np.full(len(b),np.nan),where=remaining>0)
        effect=jk((l-r)/w,loo)
        diag=k[0]=='affinity' and k[2]!='higher_observed'
        ok=len(b)>=15 and b.weight.max()/w<=.2
        if not ok or diag:effect['p']=np.nan
        rows.append(dict(design=k[0],comparison=k[1],measurement=k[2],chromosomes=len(b),weight=w,
                         cells=b.cells.sum(),left=l/w,right=r/w,ratio=l/r if r>0 and not diag else np.nan,
                         max_weight_share=b.weight.max()/w,units='score_or_log2_AF' if diag else 'proportion',
                         status='diagnostic' if diag else ('supported' if ok else 'sparse'),**effect))
    if not rows:
        tab([dict(status='no_common_support')],dest/'ContextEffects.tsv')
        return
    z=correct(pd.DataFrame(rows))
    tab(z,dest/'ContextEffects.tsv')
    joint=[]
    for (name,metric),d in z[z.design.str.startswith('balance_')].groupby(['design','measurement']):
        if len(d)!=2 or d.p.isna().any():continue
        # Intersection-union test requires both directions, using ONE-sided component tests.
        p=max(np.where(d.estimate>0,.5*d.p,1-.5*d.p))
        joint.append(dict(anchor=name,measurement=metric,n_support=int(d.weight.min()),
                     both_positive=bool((d.estimate>0).all()),lower_of_two_differences_per_100k=d.estimate.min()*1e5,p=p))
    if joint:tab(correct(pd.DataFrame(joint)),dest/'BalancePeak.tsv')
    sub=z[(z.measurement=='same_extra_1e4')&z.design.isin(['region','family','tract'])]
    if sub.empty:return
    f,ax=plt.subplots(figsize=(9,2.2+.46*len(sub)))
    for i,r in enumerate(sub.itertuples()):
        col='#226B85' if r.status=='supported' else '#9a9a9a'
        ax.plot([r.lo*1e5,r.hi*1e5],[i,i],color=col,lw=2)
        ax.scatter(r.estimate*1e5,i,s=35,c=col)
    ax.set_yticks(np.arange(len(sub)));ax.set_yticklabels(sub.comparison.str.replace('_',' ',regex=False))
    ax.axvline(0,color='#999999',lw=1);ax.invert_yaxis()
    ax.set_xlabel('Difference per 100,000 matched anchor sites (95% chromosome intervals)')
    f.suptitle('Same additional base in both cohorts at AF ≥0.01%',fontweight='bold')
    f.tight_layout();savefig(f,dest/'ContextEffects.png')

def prepare_index(a,exe,cache,info):
    env=os.environ;path=env.get('PCA3D_PGEN_PREFIX','')
    required=[path+'.pgen',path+'.psam',env.get('ALLELE_METADATA',''),env.get('PCA3D_HQ_VARIANTS','')]
    if a.ancient=='off' or not path or not all(Path(p).is_file() for p in required):
        if a.ancient=='required':raise FileNotFoundError('Ancient panel or metadata missing')
        info['index']='disabled_or_missing_inputs'
        return None
    import allele_measurement as am
    from analysis_integrity import panel_build
    pvar=am.panel_pvar(path)
    if panel_build(pvar)!='GRCh38':raise ValueError('Ancient variants must use the preserved GRCh38 row order')
    hq=Path(required[-1])
    def stamp(p):return [str(p.resolve()),p.stat().st_size,p.stat().st_mtime_ns]
    key=dict(hq=stamp(hq),pvar=stamp(pvar),algorithm=2)
    folder=cache/'HQ';folder.mkdir(exist_ok=True);rec=folder/'ready.json'
    for x in required:info.setdefault('ancient_files',[]).append(stamp(Path(x)))
    if rec.is_file() and not a.refresh:
        d=json.loads(rec.read_text())
        if d['inputs']==key and all((folder/f).is_file() and sha(folder/f)==s for f,s in d['files'].items()):
            info['index']=d
            return folder
    rec.unlink(missing_ok=True)
    with tempfile.TemporaryDirectory(dir=cache) as t:
        if pvar.suffix=='.zst':
            import zstandard
            with open(pvar,'rb') as fi,open(Path(t)/'rows.tsv','wb') as fo:zstandard.ZstdDecompressor().copy_stream(fi,fo)
            pvar=Path(t)/'rows.tsv'
        result=subprocess.check_output([str(exe),'--index',str(hq),str(pvar),t],text=True)
        keys=['HQ_autosomal_rows','HQ_biallelic_SNVs','mapped_unique','n_pvar','absent_ID','ambiguous_keys']
        counts=dict(zip(keys,map(int,result.split())))
        files={}
        for c in CH:
            x=c+'.hq';files[x]=sha(Path(t)/x);os.replace(Path(t)/x,folder/x)
        info['index']=dict(inputs=key,counts=counts,files=files)
        rec.write_text(json.dumps(info['index'],indent=2))
    return folder

# Figure 3a-f. Positions are GRCh37, not GRCh38. Letters refer to the forward
# strand changing allele in the paper, not to the PVAR's ALT index.
# Approximate values are only those stated in the article text.
REFS=[
 ('a','HLA-DQB1','rs3891176','chr6',32634318,'C','A',12.37,[(4000,0),(0,20)]),
 ('b','ABO','rs8176746','chr9',136131322,'G','T',10.44,[(6000,0),(0,10)]),
 ('c','TCHH','rs11803731','chr1',152083325,'A','T',9.60,[(7000,50),(0,20)]),
 ('d','TYK2','rs34536443','chr19',10463118,'G','C',5.62,[(9000,0),(3000,9),(0,3)]),
 ('e','HLA-DRB1','rs3135388','chr6',32413051,'G','A',12.57,[(6000,0),(2000,16)]),
 ('f','HFE','rs1800562','chr6',26093141,'G','A',6.23,[(5000,1),(2000,5),(0,4)]),
 ('ai','HFE control','rs1799945','chr6',26091179,'C','G',1.27,[])
]
def sample_data():
    import chronology as ct
    prefix=os.environ['PCA3D_PGEN_PREFIX']
    samples,_=ct.allele_load_samples(os.environ['ALLELE_METADATA'],prefix+'.psam',1000,10000)
    people,_=ct.joint_sample_cells(samples,type('Options',(),{})())
    ages=np.array([s.get('age_bp') if s.get('age_bp') is not None else np.nan for s in people],float)
    ancient=np.array([s['age_scope'] in {'primary_ancient','older_ancient_descriptive'} for s in people])
    modern=np.array([s['cohort']=='modern' and s.get('include')=='1' for s in people])
    if not ancient.sum() or not np.isfinite(ages[ancient]).all():raise ValueError('Failed ancient sample assignment')
    return prefix,people,ages,ancient,modern

def pub_stats(path,dest,hits=None,pub=None,extra=()):
    rr=pd.read_table(REF,keep_default_na=False)
    anchors=set(zip(rr.chrom,rr.pos37)) | {(r[3],r[4]) for r in REFS}
    anchors.update(extra)
    positions={p for c,p in anchors}
    diagnostics=[]
    # Verify provided aggregate statistics without substituting them for genotypes.
    if not path.is_file():return {},dict(published_stats='not_supplied')
    sample={};sites={x[2] for x in REFS}
    total=passn=large=0
    # Skip leading metadata only, keeping a possible #CHROM header.
    compressed = path.suffix in {'.gz', '.bgz'}
    skip = 0
    with (gzip.open if compressed else open)(path, 'rb') as stream:
        for line in stream:
            if not line.startswith(b'##'):
                break
            skip += 1
    for d in pd.read_table(path, compression='gzip' if compressed else 'infer', skiprows=skip,
            chunksize=300000,dtype=str,keep_default_na=False):
        d.columns=d.columns.str.lstrip('#')
        cols=['CHROM','POS','REF','ALT','RSID','X','FILTER']
        if not set(cols)<=set(d.columns):raise ValueError('Selection statistics schema mismatch')
        total+=len(d)
        valid=d.FILTER.isin(['.','PASS'])&d.CHROM.str.removeprefix('chr').isin([str(i) for i in range(1,23)])
        x=pd.to_numeric(d.X,errors='coerce').abs()
        passn+=int((valid&np.isfinite(x)).sum());large+=int((valid&np.isfinite(x)&(x>5.45)).sum())
        pos=pd.to_numeric(d.POS,errors='raise')
        for c,p,r,b,rs,score,flt in d.loc[pos.isin(positions)|d.RSID.isin(sites),cols].itertuples(index=False,name=None):
            key=('chr'+c.removeprefix('chr'),int(p))
            if key not in anchors and rs not in sites:continue
            x0=pd.to_numeric(score,errors='coerce')
            if pub is not None:pub[key].append((r,b,rs,flt,x0))
            if rs in sites or key in {(v[3],v[4]) for v in REFS}:
                diagnostics.append(dict(chrom=key[0],pos37=key[1],ref=r,alt=b,rsid=rs,X=x0,FILTER=flt))
        if hits is not None:
            for c,p,r,b,rs,score,flt in d.loc[valid&np.isfinite(x)&(x>5.45),cols].itertuples(index=False,name=None):
                hits['chr'+c.removeprefix('chr')].append((int(p),r,b,rs,float(score)))
        for _,r in d.loc[valid&d.RSID.isin(sites)&np.isfinite(x),cols].iterrows():
            key=(r.RSID,'chr'+r.CHROM.removeprefix('chr'),int(r.POS),frozenset([r.REF,r.ALT]))
            if key in sample:raise ValueError('Duplicate sentinel in published statistics')
            sample[key]=abs(float(r.X))
    if diagnostics:tab(diagnostics,dest/'ReichSentinelRecords.tsv')
    return sample,dict(published_stats=str(path),rows=total,passing_finite_X=passn,variants_absX_gt_5p45=large,
        LD_independent_loci='not_estimated',published_independent_loci=479,published_outside_HLA=410)

def trajectory(calls,ages,anc,mod):
    valid=calls>=0
    def one(k):
        values=calls[valid&k];n=2*len(values)
        if not n:return [0,0,np.nan,np.nan,np.nan]
        ac=int(values.sum());p=count_af(ac,n)
        # Descriptive Wilson limits. Counts are imputed, with no independence claim.
        c=(p+1.96**2/(2*n))/(1+1.96**2/n)
        h=1.96*np.sqrt(p*(1-p)/n+1.96**2/(4*n*n))/(1+1.96**2/n)
        return [int(n//2),ac,100*p,100*max(0,c-h),100*min(1,c+h)]
    g=pd.DataFrame([[u,*one(anc&(ages>=u-500)&(ages<u+500))] for u in range(500,9501,100)],
        columns=['bp','n','AC','pct','lo','hi'])
    g['GP_pct']=np.nan
    try:
        from sklearn.gaussian_process import GaussianProcessRegressor
        from sklearn.gaussian_process.kernels import RationalQuadratic
        ix=g.pct.notna()
        if ix.sum()>=5:
            k=1.0*RationalQuadratic(length_scale=1000,length_scale_bounds=(10,1e6))
            gp=GaussianProcessRegressor(kernel=k,alpha=1e-4,random_state=777)
            gp.fit(g.loc[ix,['bp']].values,g.loc[ix,'pct'].values/100)
            g.loc[ix,'GP_pct']=100*np.clip(gp.predict(g.loc[ix,['bp']].values),0,1)
    except ImportError:pass
    g.loc[len(g)]=[0,*one(mod),np.nan]
    return g

def summarize_trajectory(curve,anchors,rs):
    b=curve.set_index('bp');rows=[]
    for label,sub in [('ancient_only',500),('modern_proxy',0)]:
        for (u,expect),(v,expect2) in zip(anchors,anchors[1:]):
            if v!=0 and label=='modern_proxy':continue
            j=v or sub
            first,last=b.loc[u],b.loc[j];delta=last.pct-first.pct
            enough=min(first.n,last.n)>=30 and np.isfinite(delta)
            rows.append(dict(rsid=rs,scope=label if v==0 else 'ancient_only',older_BP=u,newer_BP=j,n_old=first.n,n_new=last.n,
                older_pct=first.pct,newer_pct=last.pct,article_approx_old_pct=expect,article_approx_new_pct=expect2,
                observed_change_pp=delta,article_approx_change_pp=expect2-expect,
                direction='not_testable' if not enough else 'concordant' if delta*(expect2-expect)>0 else 'discordant',
                effect_difference_pp=delta-(expect2-expect),equivalence_test='not_performed'))
    return rows

def reich(a,index,dest,info):
    import allele_measurement as am
    prefix,people,ages,anc,mod=sample_data()
    hq=Path(os.environ['PCA3D_HQ_VARIANTS'])
    path=Path(os.getenv('ALLELE_SELECTION_STATS') or hq.parent/'Selection_Summary_Statistics_01OCT2025.tsv.gz')
    hits,pub=defaultdict(list),defaultdict(list)
    pairs=paired_targets(a,index) if a is not None and not getattr(a,'partial',False) else None
    extra=set() if pairs is None else set(zip(pairs.chrom,pairs.pos37))
    refs,sg=pub_stats(path,dest,hits,pub,extra)
    candidates=defaultdict(list);verify=set()
    leads=pd.read_table(REF)
    for c in set(r[3] for r in REFS) | (set(leads.chrom) if a is not None else set()):
        targets={(r[4],r[6]) for r in REFS if r[3]==c}
        if a is not None:targets.update(zip(leads.loc[leads.chrom==c,'pos37'],leads.loc[leads.chrom==c,'to_base']))
        rows=lookup(index/(c+'.hq'),{pos for pos,b in targets})
        for pos,base in targets:
            candidates[c,pos]=rows[pos]
            verify.update((c,x[0]) for x in rows[pos] if x[1]==base)
    raw_checks={('chr19',10352442):[],('chr6',32445274):[],('chr6',26092913):[]} if getattr(a,'action','') in ('reich','run') and not getattr(a,'partial',False) else {}
    verify.update(raw_checks)
    safe=safe_ref_sites(am.panel_pvar(prefix),verify,raw_checks) if verify else set()
    counts=info['index']['counts']
    desc=dict(ancient=int(anc.sum()),modern=int(mod.sum()),unrelated_ancient_expected=13936,
              all_ancient_published=15836,modern_published=6438,n_psam=len(people),in_10k=int((anc&(ages<=10000)).sum()),
              HQ_autosomal_expected=9739624,published_SNVs=8074573,**counts,**sg)
    qc=[];curves=[];result=[]
    fig,ax=plt.subplots(2,3,figsize=(13,7.7))
    with am.open_pgen_with_pvar(prefix+'.pgen',am.panel_pvar(prefix),len(people)) as reader:
        if reader.get_variant_ct()!=counts['n_pvar']:raise ValueError('PVAR/PGEN row count differs')
        for i,(part,name,rs,c,pos,old,base,absx,targets) in enumerate(REFS):
            key=(rs,c,pos,frozenset([old,base]));val=refs.get(key,np.nan)
            meta=dict(panel=part,rsid=rs,display=name,chrom=c,pos37=pos,derived=base,other=old,
                      fig3_abs_X=absx if i<3 else np.nan,file_abs_X=val,file_minus_figure_abs_X=val-absx if i<3 else np.nan,
                      segmented_X=({3:'5.62 / 7.15',4:'12.57 / 6.60',5:'6.23 / 2.54',6:'1.27 / 3.52'}).get(i,''),
                      n_HQ_position=len(candidates[c,pos]),n_summary_position=len(pub[c,pos]),
                      table_status='segmented_not_comparable' if i>=3 else 'check' if not np.isfinite(val) else 'agrees_to_rounding' if abs(val-absx)<=.005001 else 'discrepant')
            rows=candidates[c,pos]
            ok=[x for x in rows if {x[1],x[2]}=={old,base}]
            if i<6:
                plot=ax.flat[i];plot.set_title(name+'   '+rs+' '+base,fontsize=11,fontweight='bold')
                plot.set_xlim(10050,-370);plot.set_xticks([10000,7500,5000,2500,0]);plot.grid(axis='y',alpha=.15)
                if i//3:plot.set_xlabel('Years before present')
                if i%3==0:plot.set_ylabel('Allele frequency (%)')
            if len(ok)!=1 or (ok[0][1]==base and (c,ok[0][0]) not in safe):
                qc.append(dict(meta,marker_status='unverified_REF' if len(ok)==1 else 'missing_or_ambiguous'))
                if i<6:plot.text(.5,.5,'Not evaluable',ha='center',transform=plot.transAxes)
                continue
            pos38,r,b,idx=ok[0]
            code=int(b==base)
            values=am.read_counted_dosage(reader,dict(status='assayed_pass',mode='pgen_allele',pvar_index=idx,allele_idx=code),len(people))
            cur=trajectory(values,ages,anc,mod);cur['rsid']=rs;cur['derived']=base;curves.append(cur)
            qc.append(dict(meta,marker_status='mapped',pos38=pos38,pvar_idx=idx,ref=r,alt=b,counted_idx=code,
                           GP_available=bool(cur.GP_pct.notna().any())))
            result+=summarize_trajectory(cur,targets,rs)
            if i>=6:continue
            g=cur[cur.bp>0]
            plot.fill_between(g.bp.values,g.lo.values,g.hi.values,alpha=.17,color=PAL[0])
            plot.plot(g.bp,g.pct,lw=1.1,color=PAL[0],alpha=.72)
            if g.GP_pct.notna().any():plot.plot(g.bp,g.GP_pct,lw=1.8,color=PAL[0])
            plot.scatter([0],cur[cur.bp==0].pct,marker='D',s=28,c=PAL[1],zorder=4)
            plot.scatter(*zip(*targets),marker='x',c='#171F25',s=47,zorder=5)
            plot.set_ylim(bottom=0)
        if raw_checks:
            diagnose_sentinels(reader,people,ages,anc,mod,raw_checks,candidates,REFS,dest)
        if a is not None:
            sg2=extended(index,reader,len(people),ages,anc,mod,hits,pub,dest,
                         getattr(a,'action','') in ('reich','run') and not getattr(a,'partial',False) and bool(hits) and int(mod.sum())==503,safe)
            desc.update(sg2)
            if pairs is not None:paired_uncertainty(reader,people,pairs,pub,dest)
    fig.suptitle('Reich study controls   /   Six published allele trajectories',fontsize=17,fontweight='bold')
    fig.text(.5,.022,'Blue   Ancient panel and 95% binomial intervals      Diamond   Local modern panel      Cross   Published approximate frequencies',ha='center',fontsize=10)
    fig.tight_layout(rect=[.025,.058,.99,.952],h_pad=2);savefig(fig,dest/'ReichTrajectories.png')
    tab(qc,dest/'ReichMarkers.tsv')
    if curves:
        raw=pd.concat(curves,ignore_index=True)
        tab(raw,dest/'ReichWindows.tsv')
        standard=pd.read_table(REF.parent/'akbari_fig3.tsv')
        val=standard.merge(raw[['rsid','bp','n','AC']],how='left',on=['rsid','bp'],validate='1:1')
        val['local_pct']=50*val.AC/val.n
        val['absolute_error_pp']=(val.local_pct-val.figure3_approx_pct).abs()
        tab(val,dest/'ReichFigure3Comparison.tsv')
        tab(val.groupby('rsid',as_index=False).agg(windows=('absolute_error_pp','count'),mae_pp=('absolute_error_pp','mean'),max_error_pp=('absolute_error_pp','max')),dest/'ReichFigure3Errors.tsv')
    if result:tab(result,dest/'ReichDirections.tsv')
    first=[r for r in result if r['scope']=='ancient_only']
    desc.update(mapped_main=sum(x['marker_status']=='mapped' for x in qc[:6]),
        ancient_arms_expected=8,arm_scope='eight_numerically_anchored_changes_excludes_late_DRB1',ancient_arms_concordant=sum(x['direction']=='concordant' for x in first),
        ancient_arms_evaluable=sum(x['direction']!='not_testable' for x in first),
        sample_n_matches=desc['ancient']==13936,hq_n_matches=counts['HQ_autosomal_rows']==9739624,
        status='partial_external_QC_only',full_GLMM='not_reproduced')
    desc['needs_review']=not(desc['mapped_main']==6 and desc['sample_n_matches'] and desc['hq_n_matches']
                              and desc['ancient_arms_concordant']==8) or any(r['table_status']!='agrees_to_rounding' for r in qc[:3])
    if a is not None:
        desc['needs_review']=bool(desc['needs_review'] or desc.get('reference_X_agrees',0)<int(leads.from_base.isin(list('ACGT')).sum()) or
            desc.get('possible_orientation_issues',0)>0 or desc.get('reference_measured',0)<int(leads.from_base.isin(list('ACGT')).sum()) or desc.get('LD_independent_loci')!=479 or desc.get('LD_exact_published')!=479)
    tab([desc],dest/'ReichStatus.tsv')
    info['Reich']=desc
    print('Published marker checks:',desc,flush=True)

def history(a,data,dest,info):
    """Ask about one nucleotide at a time, even where no second nucleotide was imputed."""
    import allele_measurement as am
    if data.empty:
        tab([dict(status='no_assayed_markers')],dest/'HistoryStatus.tsv')
        return
    data=data.copy()
    for k in ['rank','idx','pos','peer_rank','k']:data[k]=pd.to_numeric(data[k]).astype(int)
    for k in ['AF','peer_AF','PHRED']:data[k]=pd.to_numeric(data[k])
    if data.idx.duplicated().any():raise ValueError('Same PGEN allele used twice')
    data['support']=np.select([data.peer_rank==data['rank'],data.peer_rank>0],['same_rank','other_rank'],default='not_confirmed')
    tab(data.groupby(['k','rank','support']).size().rename('assayed').reset_index(),dest/'AncientOpportunity.tsv')
    # Establish risk sets before opening genotypes. Rank is among positive non-reference alleles.
    # Exclude internally inconsistent marginal counts before classifying support.
    dual=data[data.duplicated(['chrom','pos'],keep=False)].copy()
    excluded=set()
    if not dual.empty:
        prefix,people,ages,anc,modern=sample_data()
        relevant=anc&(ages<=10000)&np.array([s['formal'] for s in people])
        if getattr(a,'three',False):
            relevant=relevant|modern
        with am.open_pgen_with_pvar(prefix+'.pgen',am.panel_pvar(prefix),len(people)) as reader:
            for key,b in dual.sort_values('idx').groupby(['chrom','pos'],sort=False):
                calls=np.array([am.read_counted_dosage(reader,dict(status='assayed_pass',mode='pgen_allele',pvar_index=int(i),allele_idx=1),
                                      len(people))[relevant] for i in b.idx])
                if (np.maximum(calls,0).sum(0)>2).any():excluded.update(b.idx)
        data=data[~data.idx.isin(excluded)].copy()
    info['incompatible_multirow_marker_count']=len(excluded)
    data['bin']=np.floor(4*np.log2(data.AF)).astype(int)
    keys=['chrom','k','tri','base','bin']
    for pop in ['NFE','EUR']:
        if pop+'_rank' not in data:
            data[pop+'_rank']=np.nan;data[pop+'_AF']=np.nan
        for col in (pop+'_AF',pop+'_rank'):data[col]=pd.to_numeric(data[col],errors='raise')
        data['bin_'+pop]=np.floor(4*np.log2(data[pop+'_AF']))
    data['both_Western_ranks']=data['rank'].eq(data.NFE_rank)&data['rank'].eq(data.EUR_rank)&data.support.eq('same_rank')
    coverage=[]
    for c,b in data.groupby('chrom'):
        for field in ['NFE_rank','EUR_rank','both_Western_ranks']:
            n=b[field].sum() if field=='both_Western_ranks' else b[field].count()
            coverage.append(dict(chrom=c,test=field,eligible_from_catalogue=len(b),present=int(n),
                status='has_markers' if n else 'unavailable_or_no_eligible_multiallelic_sites'))
    if coverage:tab(coverage,dest/'AncientPopulationCoverage.tsv')
    # Keep all ancestry-confirmed later markers and only the control loci with AF overlap.
    keep=data['rank']>=2
    sub=data[data.both_Western_ranks]
    if len(sub):
        hit=sub.groupby(keys[:-1]+['bin_NFE','bin_EUR'])['rank'].transform('max')>=2
        keep.loc[hit.index[hit]]=True
    for strict in [False,True]:
        extra=['bin_peer'] if strict else []
        d=data[data.support=='same_rank'].copy() if strict else data
        if strict:
            data['bin_peer']=np.floor(4*np.log2(data.peer_AF))
            d['bin_peer']=data.loc[d.index,'bin_peer']
        hits=d.groupby(keys+extra)['rank'].transform('max')>=2
        keep.loc[hits.index[hits]]=True
    d=data[keep].sort_values('idx').reset_index(drop=True)
    if d.empty:
        tab([dict(status='no_assayed_later_alleles')],dest/'HistoryStatus.tsv')
        return
    prefix,people,ages,anc,modern=sample_data()
    anc=anc&(ages<=10000)&np.array([s['formal'] for s in people])
    tech=np.array([am.stats_technology(s) for s in people]);reg=np.array([s['region'] for s in people])
    masks={'oldest':anc&(ages>=8000),'early':anc&(ages>=5000)&(ages<8000),
        'middle':anc&(ages>=2000)&(ages<5000),'recent':anc&(ages<2000),'modern':modern}
    regions=sorted(set(reg[anc]))
    for k in ['early','oldest']:
        masks[k+'_shotgun']=masks[k]&(tech=='shotgun_label')
        masks[k+'_capture']=masks[k]&(tech=='capture_label')
    core=getattr(a,'three',False)
    # Common region × source strata for fixed composition of the ancient sample.
    fixed=[]
    if core:
        for region in regions:
            for label in ('shotgun_label','capture_label'):
                ix=(reg==region)&(tech==label)
                common=min(int((ix&masks[k]).sum()) for k in ('early','middle','recent'))
                if common<20:continue
                tag='cell'+str(len(fixed))
                fixed.append((tag,common,region,label))
                for k in ('early','middle','recent'):masks[tag+'_'+k]=ix&masks[k]
        if fixed:tab([dict(tag=t,mass=w,region=r,technology=j) for t,w,r,j in fixed],dest/'H1_Strata.tsv')
    status=[dict(scope=k,n=int(m.sum()),regions=len(set(reg[m]))) for k,m in masks.items()]
    tab(status,dest/'HistoryStatus.tsv')
    # Hard calls are from an imputed panel. No sampled allele is identified as a direct DNA read.
    values=defaultdict(list)
    with am.open_pgen_with_pvar(prefix+'.pgen',am.panel_pvar(prefix),len(people)) as reader:
        for u in range(0,len(d),128):
            x=np.stack([am.read_counted_dosage(reader,dict(status='assayed_pass',mode='pgen_allele',pvar_index=int(i),allele_idx=1),len(people))
                        for i in d.idx.iloc[u:u+128]])
            for k,m in masks.items():
                v=x[:,m];n=(v>=0).sum(1);ac=np.maximum(v,0).sum(1)
                values[k+'_called'].extend(n);values[k+'_carriers'].extend((v>0).sum(1))
                values[k+'_pct'].extend(100*diploid_af(ac,n))
                if k in ('early','oldest'):
                    nr=sum((x[:,m&(reg==r)]>0).any(1).astype(int) for r in regions) if regions else np.zeros(len(v))
                    values[k+'_regions'].extend(nr)
    d=pd.concat([d,pd.DataFrame(values)],axis=1)
    for k in ['early','oldest']:
        callable_=d[k+'_called']>=max(30,.95*masks[k].sum())
        d[k+'_support']=np.where(callable_,((d[k+'_carriers']>=5)&(d[k+'_regions']>=2)).astype(float),np.nan)
        d[k+'_two_sources']=np.where(callable_&(d[k+'_shotgun_called']>=20)&(d[k+'_capture_called']>=20),
                   ((d[k+'_shotgun_carriers']>=2)&(d[k+'_capture_carriers']>=2)).astype(float),np.nan)
    ready=np.logical_and.reduce([d[k+'_called']>=max(.95*masks[k].sum(),30) for k in ['early','middle','recent']])
    d['dip_1pp']=np.where(ready,(np.minimum(d.early_pct,d.recent_pct)-d.middle_pct>1).astype(float),np.nan)
    d['peak_1pp']=np.where(ready,(d.middle_pct-np.maximum(d.early_pct,d.recent_pct)>1).astype(float),np.nan)
    d['early_minus_modern_pp']=d.early_pct-d.modern_pct
    d['band']=pd.cut(d.AF,[-1,.0001,.001,.01,.05,1.001],right=False,labels=['lt1e-4','1e-4','1e-3','1e-2','ge5e-2'])
    d['pooled_pct']=100*d.AF;d['NFE_pct']=100*d.NFE_AF;d['EUR_pct']=100*d.EUR_AF
    endpoints=['pooled_pct','NFE_pct','EUR_pct','oldest_support','early_support','oldest_two_sources','early_two_sources','oldest_pct','early_pct',
               'recent_pct','modern_pct','early_minus_modern_pp','dip_1pp','peak_1pp']
    if core:
        # A three-ancient-period minimum is distinct from a return to modern frequency.
        # Lock both the endpoint and trough dates. No minimum selected across periods.
        for name,start,low,end in [('return_modern','early','recent','modern'),
                                    ('return_middle','early','middle','modern'),
                                    ('return_deep','oldest','middle','modern')]:
            ok=np.logical_and.reduce([d[k+'_called']>=max(30,.95*masks[k].sum()) for k in (start,low,end)])
            magnitude=np.minimum(d[start+'_pct'],d[end+'_pct'])-d[low+'_pct']
            d[name+'_pp']=magnitude.where(ok)
            for floor in (1,2,5):
                metric=name+'_'+str(floor)+'pp'
                d[metric]=np.where(ok,(magnitude>floor).astype(float),np.nan)
                endpoints.append(metric)
        d['joint_ancient']=d[['oldest_support','early_support','oldest_two_sources','early_two_sources']].min(axis=1,skipna=False)
        endpoints.append('joint_ancient')
        western=np.minimum(d.NFE_pct,d.EUR_pct)
        common=d.both_Western_ranks & western.notna()
        for k in ('early','recent'):
            common&=d[k+'_called']>=max(30,.95*masks[k].sum())
        d['return_NFE_EUR_1pp']=np.where(common,(np.minimum(d.early_pct,western)-d.recent_pct>1).astype(float),np.nan)
        endpoints.append('return_NFE_EUR_1pp')
        if fixed:
            support=np.logical_and.reduce([d[t+'_'+k+'_called']>=.95*masks[t+'_'+k].sum()
                        for k in ('early','middle','recent') for t,_,_,_ in fixed])
            for k in ('early','middle','recent'):
                d[k+'_fixed_pct']=sum(w*d[t+'_'+k+'_pct'] for t,w,_,_ in fixed)/sum(w for _,w,_,_ in fixed)
            dip=np.minimum(d.early_fixed_pct,d.recent_fixed_pct)-d.middle_fixed_pct
            d['dip_fixed_1pp']=np.where(support,(dip>1).astype(float),np.nan)
            endpoints.append('dip_fixed_1pp')
            d=d.drop(columns=[c for c in d if c.startswith('cell')])
    later=d[d['rank']>=2].copy()
    table=later.groupby(['k','rank','support','band'],observed=True)[endpoints].agg(['count','mean'])
    table.columns=['_'.join(c) for c in table.columns];tab(table.reset_index(),dest/'AncientSupport.tsv')
    byregion=[]
    for tag in ['erv','kg','ygb']:
        usable=later[later[tag].notna()] if tag=='erv' else later[later[tag].isin([0,1])]
        for (rank,label,band),v in usable.groupby(['rank',tag,'band'],observed=True):
            byregion.append(dict(track=tag,subset=label,rank=rank,AF=band,n=len(v),early_evaluable=v.early_support.count(),
                early_supported=v.early_support.sum(),oldest_evaluable=v.oldest_support.count(),
                oldest_supported=v.oldest_support.sum(),mean_PHRED=v.PHRED.mean(),type='unadjusted'))
    if byregion:tab(byregion,dest/'AncientByRegion.tsv')
    later.drop(columns='idx').to_csv(dest/'AncientLaterBases.tsv.gz',index=False,sep='\t',na_rep='NA',float_format='%.9g',compression='gzip')
    out=[]
    for rank in [2,3]:
        for test in ['gnomad','concordant_both','NFE_EUR','pooled_plus_NFE_EUR']:
            b=d[d['rank'].isin([1,rank])].copy()
            strata=keys
            if test=='concordant_both':
                b=b[b.support=='same_rank']
                strata=keys+['bin_peer']
            if test in ['NFE_EUR','pooled_plus_NFE_EUR']:
                b=b[b.both_Western_ranks]
                strata=keys[:-1]+['bin_NFE','bin_EUR']
                if test.startswith('pooled'):strata+=['bin','bin_peer']
            if b.empty:continue
            agg=b.groupby(strata+['rank'])[endpoints].agg(['sum','count'])
            for v in endpoints:
                if v in ['NFE_pct','EUR_pct'] and test in ['gnomad','concordant_both']:continue
                s=agg[v].unstack('rank')
                if not all(('count',j) in s for j in [1,rank]):continue
                n1,n2=s['count',1],s['count',rank]
                w=np.minimum(n1,n2);ids=w>0
                if not ids.any():continue
                cells=pd.DataFrame({'a':w*s['sum',1]/n1,'b':w*s['sum',rank]/n2,'w':w})[ids]
                blocks=cells.groupby(level='chrom').sum()
                m=blocks.w.sum();l=blocks.b.sum();r=blocks.a.sum()
                with np.errstate(divide='ignore',invalid='ignore'):
                    z=jk((l-r)/m,((l-r)-(blocks.b-blocks.a))/(m-blocks.w))
                valid=len(blocks)>=15 and blocks.w.max()/m<=.2 and m>=200
                if not valid:z['p']=np.nan
                out.append(dict(rank=rank,design=test,measure=v,n_chr=len(blocks),weight=m,
                     ALT1=r/m,later=l/m,cells=len(cells),status='supported' if valid else 'sparse',**z))
    for r in [2,3]:
        for name in ['gnomad','concordant_both','NFE_EUR','pooled_plus_NFE_EUR']:
            if not any(d['rank']==r and d['design']==name for d in out):
                out.append(dict(rank=r,design=name,measure='unavailable',weight=0,chromosomes=0,p=np.nan,status='no_common_support'))
    tab(correct(pd.DataFrame(out)),dest/'AncientMatched.tsv')
    info['history']={'assayed_later_bases':len(later),'assayed_matched_or_later':len(d),'evidence':'imputed_positive_carriers'}

def secondary(path,dest,g):
    """Exploratory only. The three-way multinomial approximation is a sensitivity model."""
    d=g[g.local_order.eq(1)&~(g.chrom.eq('chr6')&g.pos.between(25000000,35000000))].copy()
    rows=[]
    # Uniform angular integration of a covariance ellipse at fixed length.
    # Input is two alternate *margins*. We do not report the remaining mass as REF.
    for start,end in [('early','recent'),('early','middle'),('middle','recent')]:
        x=d[[start+'_ALT1_pct',start+'_ALT2_pct']].to_numpy()/100
        y=d[[end+'_ALT1_pct',end+'_ALT2_pct']].to_numpy()/100
        p,q=((x+y)/2).T;u,v=(y-x).T
        keep=(np.minimum(p,q)>.01)&(p+q<.99)&(x.sum(1)<=1+1e-8)&(y.sum(1)<=1+1e-8)
        angles=np.pi*(np.arange(1024)+.5)/1024
        for th in [0,.01,.03,.05]:
            raw=(np.abs(u)>th)&(np.abs(v)>th)
            rows.append(dict(start=start,end=end,min_abs_change_pp=th*100,subset='all',n=len(d),
                             pass_both=int(raw.sum()),opposite=int((raw&(u*v<0)).sum()),model='none'))
        counts=defaultdict(list)
        for batch in np.array_split(np.where(keep)[0],32):
            a,b=p[batch,None],q[batch,None]
            h=1-a-b
            length=np.sqrt(u[batch,None]**2/a+v[batch,None]**2/b+(u[batch,None]+v[batch,None])**2/h)
            r1=np.sqrt(a*(1-a));r2=-a*b/r1
            dx=length*r1*np.cos(angles)
            dy=length*(r2*np.cos(angles)+np.sqrt(b*(1-b)-r2**2)*np.sin(angles))
            possible=(np.abs(dx)<=2*a)&(np.abs(dy)<=2*b)&(np.abs(dx+dy)<=2*h)
            for th in [0,.01,.03,.05]:
                gate=possible&(np.abs(dx)>th)&(np.abs(dy)>th)
                obs=(np.abs(u[batch])>th)&(np.abs(v[batch])>th)&(gate.sum(1)>0)
                if obs.any():
                    prob=(gate&(dx*dy<0)).sum(1)[obs]/gate.sum(1)[obs]
                    counts[th].extend(zip(d.chrom.to_numpy()[batch][obs],(u[batch]*v[batch]<0)[obs].astype(float),prob))
        for th,items in counts.items():
            m=pd.DataFrame(items,columns=['chrom','obs','ref'])
            b=m.assign(d=m.obs-m.ref).groupby('chrom').d.agg(['sum','size'])
            est=(m.obs-m.ref).mean()
            with np.errstate(divide='ignore',invalid='ignore'):
                delta=jk(est,(b['sum'].sum()-b['sum'])/(len(m)-b['size']))
            rows.append(dict(start=start,end=end,min_abs_change_pp=th*100,subset='interior_midpoints',n=keep.sum(),
                 pass_both=len(m),opposite=int(m.obs.sum()),observed_fraction=m.obs.mean(),expected_fraction=m.ref.mean(),
                 excess=est,lo=delta['lo'],hi=delta['hi'],model='angular_geometry_diagnostic_only'))
    tab(rows,dest/'CurrentTradeoff.tsv')
    d=d.dropna(subset=['AFR_g_gap','AFR_a_gap'])
    comps=[]
    for margin in [0,.02,.05]:
        for label,s in [('both_AFR_opposite',(d.AFR_g_gap>margin)&(d.AFR_a_gap>margin)),
                        ('both_AFR_same',(d.AFR_g_gap< -margin)&(d.AFR_a_gap< -margin))]:
            v=d[s];comps.append(dict(AFR_margin_pp=100*margin,group=label,n=len(v),
                early_ALT2_led=(v.early_gap_pp>0).sum(),recent_ALT2_led=(v.recent_gap_pp>0).sum(),
                mean_AF1=v.AF1.mean(),mean_AF2=v.AF2.mean(),local_order='NFE and EUR ALT1 higher',
                interpretation='unmatched_descriptive'))
    tab(comps,dest/'CurrentAncestry.tsv')
    items=[dict(file=v.name,bytes=v.stat().st_size) for v in sorted(path.glob('*.tsv'))]
    tab(items,dest/'OriginalInventory.tsv')

def priorities(src,w,info):
    """List estimates together with counterevidence. Never select a claim by minimum P."""
    notes=[]
    def get(n):return pd.read_table(w/(n+'.tsv')) if (w/(n+'.tsv')).exists() else pd.DataFrame()
    def add(topic,test,which,value,limit,unit,table):
        notes.append(dict(topic=topic,test=test,subset=which,estimate=value,units=unit,qualification=limit,source=table))
    for r in get('CurrentInteractions').itertuples():
        if r.design=='k2' and r.measure in ['PHRED','splice_abs','unused_PHRED'] and r.first=='AF_ge_1over1024':
            add('AVI','higher minus lower AF gap',r.cohort+' '+r.measure,r.estimate,'different loci, secondary threshold analysis','score','CurrentInteractions')
    for r in get('CurrentHistory').itertuples():
        if r.mask=='no_MHC' and r.panel=='primary' and r.base=='ALT2' and r.modern_AF2=='all' and r.cut_pp in [0,1]:
            add('history','early ALT2 above '+str(r.cut_pp)+'%',f'{r.early_above}/{r.n}',r.early_above/r.n,
                'imputed accessible subset, highly enriched for common alleles','fraction','CurrentHistory')
    old=source(src,'balance_effects.tsv')
    for r in old[(old.measure=='any_extra_per_100k')&old.comparison.str.startswith('peak_')].itertuples():
        add('balance',r.comparison,r.source+' '+str(r.cutoff),r.estimate,'secondary idea, require both shoulders in both cohorts','per 100k','balance_effects')
    for r in source(src,'turnover_modern.tsv').itertuples():
        if r.fold==2:add('population','same direction among gnomAD flips',str(r.peer)+' '+str(r.cut),r.replication_pct,
                    'modern ancestry pattern, not historical change','percent','turnover_modern')
    for r in source(src,'age_pairs.tsv').itertuples():
        if r.arm=='difference':add('history','matched time slope',r.design,r.estimate,
                'pairs='+str(r.pairs)+', inspect chromosome interval','AF per millennium','age_pairs')
    for r in get('CurrentRegions').itertuples():
        if r.sensitivity=='exclude_mask' and r.population=='ALL' and r.outcome=='multi_ALT' and (r.scope!='original' or r.region.startswith('archaic:')):
            add('location',r.region,r.target,r.oe,'annotation only, unphased overlap','O/E','CurrentRegions')
    for r in get('GradientEstimates').itertuples():
        if r.measure=='PHRED' and (r.stratum in ['all','near_0.001','far_0.001'] or r.stratum.startswith('zone_')):
            add('AVI',r.design+' '+r.contrast,r.cohort+' '+r.stratum,r.estimate,r.status+'; scalar magnitude only','PHRED','GradientEstimates')
    for r in get('ContextEffects').itertuples():
        if hasattr(r,'measurement') and r.measurement in ['same_extra_1e4','higher_observed','two_same_extras_1e4']:
            add('context',r.design+' '+r.comparison,r.measurement,r.estimate,r.status+'; both catalogues required','difference in proportions','ContextEffects')
    for r in get('AncientMatched').itertuples():
        if hasattr(r,'design') and r.measure in ['early_support','oldest_support','early_two_sources']:
            add('history','ALT'+str(r.rank)+' minus ALT1 '+r.measure,r.design,r.estimate,r.status+'; imputed, not direct reads','difference in proportions','AncientMatched')
    for r in get('CurrentHistoryMatched').itertuples():
        if r.log2_subdivisions==4 and r.measure in ('early_pct','early_over_1pct','recent_minus_early_pp'):
            add('history','matched '+r.measure,r.anchor,r.estimate,'common support changes with anchor','percentage points','CurrentHistoryMatched')
    time=get('TimeTests')
    if not time.empty and 'pc_balanced' in time:
        for _,r in time[time.pc_balanced==True].iterrows():
            add('dated_AVI',str(r.get('readout'))+' '+str(r.get('estimand')),str(r.get('design'))+' '+str(r.get('panel'))+' '+str(r.get('start'))+' to '+str(r.get('end')),r.get('estimate'),str(r.get('status')),'see TimeTests','TimeTests')
    status=get('ReichStatus')
    if len(status):
        add('Reich','ancient trajectory arms concordant','Figure 3a-f',status.iloc[0].get('ancient_arms_concordant',np.nan),
            status.status.iat[0],'count out of 8, check evaluable denominator','ReichStatus')
    tab(notes,w/'EvidenceReview.tsv')

def history_comparator(g,w):
    # The old extract includes dated ALT frequencies but only modern NFE/EUR differences.
    # Match on pooled AF and repeat using a separate recent West Eurasian anchor.
    z=g[g.local_order.eq(1)&~(g.chrom.eq('chr6')&g.pos.between(25000000,35000000))].copy()
    x=pd.concat([pd.DataFrame(dict(chrom=z.chrom,ref=z.ref,base=z[f'ALT{i}'],rank=i,
        modern_pct=100*z[f'AF{i}'],early_pct=z[f'early_ALT{i}_pct'],middle_pct=z[f'middle_ALT{i}_pct'],
        recent_pct=z[f'recent_ALT{i}_pct'])) for i in [1,2]],ignore_index=True)
    x['early_positive_pct']=100.*(x.early_pct>0)
    x['early_over_1pct']=100.*(x.early_pct>1)
    x['all_over_1pct']=100.*(x[['early_pct','middle_pct','recent_pct']].min(axis=1)>1)
    x['recent_minus_early_pp']=x.recent_pct-x.early_pct
    fields=['early_positive_pct','early_over_1pct','all_over_1pct','early_pct','middle_pct','recent_pct',
            'modern_pct','recent_minus_early_pp']
    out=[]
    for anchor in ['modern_pct','recent_pct']:
        b=x[x[anchor]>0].dropna().copy()
        for step in [2,4,8]:
            b['bin']=np.floor(step*np.log2(b[anchor]/100))
            h=b.groupby(['chrom','ref','base','bin','rank'])
            n=h.size().unstack('rank').dropna()
            if n.empty or len(n.columns)!=2:continue
            mass=n.min(axis=1);v=h[fields].mean().unstack('rank').loc[n.index]
            for f in fields:
                d=pd.DataFrame(dict(w=mass,a=v[f,1]*mass,b=v[f,2]*mass)).groupby(level=0).sum()
                a=d.a.sum();c=d.b.sum();k=d.w.sum()
                with np.errstate(divide='ignore',invalid='ignore'):
                    q=jk((c-a)/k,(c-a-d.b+d.a)/(k-d.w))
                out.append(dict(anchor=anchor,log2_subdivisions=step,measure=f,weight=k,chromosomes=len(d),
                    matched_ALT1=a/k,matched_ALT2=c/k,unit='percentage points',**q))
    if out:tab(correct(pd.DataFrame(out)),w/'CurrentHistoryMatched.tsv')

# Control panel, LD pruning and safeguards for split records
REF=Path(__file__).resolve().parents[1]/'config/akbari479_hg38.tsv'
def greedy(x,score):
    """Complete, polymorphic columns of the 503 comparator genotypes; variants in rows."""
    x=np.array(x,dtype=float,copy=True);score=np.asarray(score,float)
    if x.ndim!=2 or len(x)!=len(score) or not np.isfinite(x).all() or (x<0).any() or (x>2).any() or not np.isfinite(score).all():
        raise ValueError('Invalid LD matrix or X')
    x-=x.mean(axis=1,keepdims=True);scale=np.linalg.norm(x,axis=1)
    if not (scale>0).all():raise ValueError('Monomorphic LD marker')
    x/=scale[:,None]
    order=np.argsort(-np.abs(score),kind='stable');owner=np.full(len(x),-1,dtype=int)
    for i in order:
        if owner[i]>=0:continue
        owner[i]=i
        # No window truncation. Do not allow a non-lead to prune a neighbour.
        owner[(owner<0)&((x@x[i])**2>.05)]=i
    return owner
def lookup(path,targets):
    out=defaultdict(list)
    with path.open() as stream:
        for line in stream:
            p38,p37,r,b,j=line.split()
            if int(p37) in targets:out[int(p37)].append((int(p38),r,b,int(j)))
    return out
def safe_ref_sites(pvar,keys,diagnostic=None):
    """Count all rows, including failed FILTER records. Restrict raw diagnostics to specified sites."""
    if not keys:return set()
    from chronology import text_input
    count=defaultdict(int)
    lookup_keys={(c.removeprefix('chr'),str(x)):(c,x) for c,x in keys}
    with text_input(Path(pvar)) as stream:
        h=None;idx=-1
        for line in stream:
            if line.startswith('##') or not line.strip():continue
            if h is None:
                h={k.lstrip('#'):j for j,k in enumerate(line.split())}
                if not {'CHROM','POS','REF','ALT','ID'}<=h.keys():raise ValueError('PVAR header')
                end=max(h['CHROM'],h['POS'])+1
                continue
            idx+=1
            row=line.split(None,end)
            k=lookup_keys.get((row[h['CHROM']].removeprefix('chr'),row[h['POS']]))
            if k is None:continue
            count[k]+=1
            if diagnostic is not None and k in diagnostic:
                row=line.split()
                diagnostic[k].append((idx,row[h['ID']],row[h['REF']],row[h['ALT']],row[h['FILTER']] if 'FILTER' in h else '.'))
    return {k for k,v in count.items() if v==1}

def diagnose_sentinels(reader,people,ages,anc,mod,info,candidates,refs,dest):
    """Separate assay audit. Non-HQ observations never enter the primary analysis."""
    import allele_measurement as am
    controls={'rs34536443':10352442,'rs3135388':32445274,'rs1800562':26092913}
    flags=[];series=[]
    for _,gene,rs,c,p,old,base,*_ in refs:
        if rs not in controls:continue
        key=c,controls[rs]
        rows=info[key]
        meta=dict(rsid=rs,chrom=c,pos37=p,pos38=key[1],counted=base,n_raw=len(rows),n_HQ=len(candidates[c,p]))
        if not rows:flags.append(dict(meta,status='not_in_raw_panel'));continue
        for idx,ident,r,b,filt in rows:
            x=dict(meta,pvar_idx=idx,ID=ident,REF=r,ALT=b,FILTER=filt)
            if len(rows)!=1:x['status']='split_or_ambiguous'
            elif {r,b}!={old,base}:x['status']='allele_mismatch'
            elif filt not in ('.','PASS'):x['status']='failed_filter'
            elif any(idx==v[3] for v in candidates[c,p]):x['status']='in_HQ'
            else:
                x['status']='outside_HQ_diagnostic_only'
                v=am.read_counted_dosage(reader,dict(status='assayed_pass',mode='pgen_allele',pvar_index=idx,allele_idx=int(b==base)),len(people))
                z=trajectory(v,ages,anc,mod);z['rsid']=rs;z['scope']=x['status']
                series.append(z)
            flags.append(x)
    tab(flags,dest/'ReichSentinelPVAR.tsv')
    if series:tab(pd.concat(series,ignore_index=True),dest/'ReichOutsideHQ.tsv')

def extended(index,reader,n,age,anc,mod,hits,pub,dest,do_ld,safe_ref):
    import allele_measurement as am
    ref=pd.read_table(REF,keep_default_na=False)
    if len(ref)!=479 or ref.duplicated(['chrom','pos37']).any():raise ValueError('Reference identity')
    entries=[];ldrows=[];stats=[]
    points_ref=pd.read_table(REF.parent/'akbari_windows.tsv',keep_default_na=False)
    if (points_ref.duplicated(['panel_id','bp']).any() or len(points_ref)!=9*479 or
        set(points_ref.bp)!=set(range(500,9000,1000)) or
        len(points_ref.merge(ref,on=['panel_id','rsid'],validate='m:1'))!=9*479):
        raise ValueError('Invalid Supplementary Figure 5 windows')
    bins={bp:anc&(age>=bp-500)&(age<bp+500) for bp in range(500,9000,1000)}
    windows=[]
    periods={'8_10':anc&(age>=8000)&(age<=10000),'5_8':anc&(age>=5000)&(age<8000),
             '2_5':anc&(age>=2000)&(age<5000),'0_2':anc&(age<2000)&(age>=0),'modern':mod}
    def read(idx,code):
        return am.read_counted_dosage(reader,dict(status='assayed_pass',mode='pgen_allele',
                    pvar_index=idx,allele_idx=code),n)
    for c in CH:
        refs=ref[ref.chrom==c];high=hits.get(c,[])
        if not len(refs) and not high:continue
        wanted=set(refs.pos37)
        if do_ld:wanted.update(row[0] for row in high)
        file=index/(c+'.hq')
        if not file.is_file():raise FileNotFoundError(file)
        loc=lookup(file,wanted)
        for z in refs.itertuples(index=False):
            row=dict(z._asdict())
            cand=pub.get((c,z.pos37),[])
            pair={z.from_base,z.to_base}
            matched=[v for v in cand if {v[0],v[1]}==pair]
            row.update(n_stats_at_position=len(cand),n_stats_same_pair=len(matched),match='missing_or_ambiguous')
            if len(matched)==1:
                r,b,rs,flt,x=matched[0]
                row.update(file_X=x,file_filter=flt,file_rsid=rs,rsid_matches=rs==z.rsid,
                           absX_agrees=bool(abs(abs(x)-z.absX)<=.005001) if np.isfinite(x) else False)
            options=[v for v in loc[z.pos37] if {v[1],v[2]}==pair and v[0]==z.pos38]
            if z.from_base not in 'ACGT' or len(z.from_base)!=1:row['match']='unresolved_start_symbol'
            elif len(options)==1:
                p38,r,b,j=options[0];code=int(b==z.to_base)
                if code==0 and (c,p38) not in safe_ref:
                    row['match']='REF_not_verified_single_record'
                else:
                    v=read(j,code)
                    row.update(match='measured',counted_idx=code)
                    for label,mask in periods.items():
                        arr=v[mask&(v>=0)]
                        row[label+'_called']=len(arr)
                        row[label+'_pct']=100*count_af(int(arr.sum()),2*len(arr)) if len(arr) else np.nan
                    for bp,mask in bins.items():
                        arr=v[mask&(v>=0)]
                        windows.append([z.panel_id,bp,len(arr),int(arr.sum()),100*count_af(int(arr.sum()),2*len(arr)) if len(arr) else np.nan])
                    delta=row['0_2_pct']-row['5_8_pct']
                    row['unadjusted_change_pp']=delta
                    if np.isfinite(delta) and delta!=0:row['agrees_with_published_s_sign']=int(z.s_percent*delta>0)
            entries.append(row)
        if not do_ld:continue
        usable=[];genotypes=[];used=set()
        counts=defaultdict(int)
        for pos,r,b,rs,x in high:
            if len(r)!=1 or len(b)!=1 or r not in 'ACGT' or b not in 'ACGT':counts['not_snv']+=1;continue
            candidates=[v for v in loc[pos] if v[1]==r and v[2]==b]
            if len(candidates)!=1:counts['unmapped']+=1;continue
            q,_,_,j=candidates[0]
            if j in used:raise ValueError('Repeated LD candidate')
            used.add(j)
            gt=read(j,1)[mod]
            if (gt<0).any():counts['incomplete']+=1;continue
            if gt.std()==0:counts['monomorphic']+=1;continue
            usable.append((pos,r,b,rs,x,q));genotypes.append(gt)
        leads=0
        if usable:
            owner=greedy(np.stack(genotypes),[u[4] for u in usable])
            points={(t.pos37,frozenset([t.from_base,t.to_base])) for t in refs.itertuples()}
            for i,(pos,r,b,rs,x,q) in enumerate(usable):
                islead=i==owner[i];leads+=int(islead)
                ldrows.append(dict(chrom=c,pos37=pos,pos38=q,REF=r,ALT=b,RSID=rs,X=x,lead=islead,
                    lead_pos37=usable[owner[i]][0],lead_rsid=usable[owner[i]][3],published_exact=(pos,frozenset((r,b))) in points))
        stats.append(dict(chrom=c,n_candidates=len(high),n_ld=len(usable),n_leads=leads,**counts))
    e=pd.DataFrame(entries)
    measured=pd.DataFrame(windows,columns=['panel_id','bp','n','AC','local_pct'])
    represented=points_ref.merge(measured,on=['panel_id','bp'],how='left',validate='1:1')
    represented['error_pp']=represented.local_pct-represented.published_approx_pct
    represented['abs_error_pp']=represented.error_pp.abs()
    represented['complement_error_pp']=(100-represented.local_pct-represented.published_approx_pct).abs()
    err=represented.groupby('panel_id',as_index=False).agg(windows=('error_pp','count'),
        mae_pp=('abs_error_pp','mean'),max_abs_pp=('abs_error_pp','max'),complement_mae_pp=('complement_error_pp','mean'))
    # This can flag an orientation problem. Never invert labels or substitute inferred REF counts.
    err['check_orientation']=(err.windows==9)&(err.complement_mae_pp<err.mae_pp)
    e=e.merge(err,on='panel_id',validate='1:1')
    tab(represented,dest/'Reich479Windows.tsv')
    tab(e,dest/'Reich479.tsv')
    d=dict(complete_9bin_leads=int((err.windows==9).sum()),median_9bin_mae_pp=float(err[err.windows==9].mae_pp.median()) if (err.windows==9).any() else None,
           possible_orientation_issues=int(err.check_orientation.sum()),lead_reference_rows=len(e),reference_measured=int(e.match.eq('measured').sum()),
           reference_X_agrees=int(e.get('absX_agrees',pd.Series(dtype=float)).eq(True).sum()),
           reference_sign_n=int(e.get('agrees_with_published_s_sign',pd.Series(dtype=float)).count()),
           reference_sign_agree=int(e.get('agrees_with_published_s_sign',pd.Series(dtype=float)).sum()),
           reference_sign_scope='unadjusted_5-8_vs_0-2_ka_not_GLMM')
    if do_ld:
        tab(pd.DataFrame(stats).fillna(0),dest/'ReichLDCounts.tsv')
        d['LD_independent_loci']='not_estimable'
        if ldrows:
            v=pd.DataFrame(ldrows);tab(v,dest/'ReichLD.tsv')
            d.update(LD_independent_loci=int(v.lead.sum()),LD_exact_published=int((v.lead&v.published_exact).sum()),
                     LD_reference_n=int(mod.sum()),LD_scope='sensitivity_HQ_SNV_complete_503_dosage_r2_within_chromosome')
    return d

def paired_targets(args,index):
    """Locate the two actual alternate rows in the existing HQ index. Never infer a REF dosage."""
    if not getattr(args,'source',None) or not args.source.exists():return None
    frame=source(args.source,'turnover_loci.tsv')
    out=[]
    for chrom,s in frame.groupby('chrom'):
        ix=defaultdict(list)
        keep=set(s.pos)
        with (index/(chrom+'.hq')).open() as inp:
            for line in inp:
                pos,p37,r,b,j=line.split()
                if int(pos) in keep:ix[int(pos),r,b].append((int(p37),int(j)))
        for z in s.itertuples():
            a,b=[ix[z.pos,z.ref,base] for base in [z.ALT1,z.ALT2]]
            ok=len(a)==len(b)==1 and a[0][0]==b[0][0] and a[0][1]!=b[0][1]
            out.append(dict(chrom=chrom,pos=z.pos,ref=z.ref,ALT1=z.ALT1,ALT2=z.ALT2,
                            pos37=a[0][0] if ok else -1,row1=a[0][1] if ok else -1,row2=b[0][1] if ok else -1,
                            d1=z.recent_ALT1_pct-z.early_ALT1_pct,d2=z.recent_ALT2_pct-z.early_ALT2_pct,
                            gap_var=z.swing_noise_pp2))
    return pd.DataFrame(out)

def paired_uncertainty(reader,people,pairs,published,dest):
    """Keep the within-person covariance. A small point estimate for the sum alone is not equivalence."""
    from turnover import common_cells,period,EPOCHS,groups_weights
    from allele_measurement import stats_technology,read_counted_dosage
    meta={i:dict(period=period(s['age_bp']),region=s['region'],tech=stats_technology(s))
         for i,s in enumerate(people) if s.get('age_scope')=='primary_ancient' and s['formal'] and 0<=s['age_bp']<=10000}
    cells=common_cells(meta,EPOCHS,['region','tech'])
    if not cells:raise ValueError('No eligible ancient strata')
    weights=groups_weights(cells)
    def dose(i):
        return read_counted_dosage(reader,dict(status='assayed_pass',mode='pgen_allele',
                    pvar_index=int(i),allele_idx=1),len(people))
    results=[]
    regional=[]
    for v in pairs.itertuples(index=False):
        record={k:getattr(v,k) for k in ('chrom','pos','ref','ALT1','ALT2','pos37')}
        results.append(record)
        if v.row1<0:
            record['status']='not_uniquely_indexed'
            continue
        for j,base in enumerate([v.ALT1,v.ALT2],1):
            rec=[w for w in published.get((v.chrom,v.pos37),[]) if w[:2]==(v.ref,base)]
            record['matches'+str(j)]=len(rec)
            if len(rec)==1:
                _,_,rs,flt,x=rec[0]
                record.update({f'X{j}':x,f'FILTER{j}':flt,f'rsid{j}':rs})
        # Counts are scaled to percentage points before estimating the covariance.
        g=diploid_percent(np.column_stack([dose(v.row1),dose(v.row2)]))
        for region in sorted({k[0] for k in cells}):
            sub={k:h for k,h in cells.items() if k[0]==region}
            rw=groups_weights(sub)
            r={k:getattr(v,k) for k in ('chrom','pos','ref','ALT1','ALT2')}
            r['region']=region
            for epoch in EPOCHS:
                z=sum(w*g[sub[k][epoch]].mean(0) for k,w in rw.items())
                r[epoch+'_ALT1'],r[epoch+'_ALT2']=z
            regional.append(r)
        delta=np.zeros(2);cov=np.zeros((2,2))
        for k,w in weights.items():
            for epoch,sign in (('early',-1),('recent',1)):
                q=g[cells[k][epoch]]
                if (q<0).any() or (q.sum(axis=1)>100).any():raise ValueError('Incompatible paired call')
                delta+=sign*w*q.mean(axis=0)
                cov+=w*w*np.cov(q.T,ddof=1)/len(q)
        record['status']='verified'
        record['covariance_pp2']=cov[0,1]
        for name,u in [('ALT1',[1,0]),('ALT2',[0,1]),('sum',[1,1]),('gap',[-1,1])]:
            z=float(delta@u);se=float(np.sqrt(max(0,np.dot(u,cov@u))))
            record.update({name+'_change_pp':z,name+'_se':se,name+'_lo95':z-1.959964*se,name+'_hi95':z+1.959964*se})
        if not np.allclose(delta,[v.d1,v.d2],atol=1e-6) or not np.isclose(record['gap_se']**2,v.gap_var,atol=1e-6):
            raise ValueError(f'{v.chrom}:{v.pos} different source panel, weights or allele order')
        record['sum_95CI_inside_1pp']=bool(abs(record['sum_change_pp'])+1.959964*record['sum_se']<1.)
    tab(results,dest/'ReichPairAudit.tsv')
    tab(regional,dest/'ReichByRegion.tsv')
