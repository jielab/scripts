"""Rebuild the Article data from validated study folders. No network or private genotypes."""
import json,os,tempfile,argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t,hypergeom
HERE=Path(__file__).resolve().parent
def jack(values):
    est=values[0]; reps=np.asarray(values[1:])
    se=np.sqrt(len(reps)-1)*reps.std();half=se*t.ppf(.975,len(reps)-1)
    return dict(estimate=est,se=se,lo=est-half,hi=est+half,p=2*t.sf(abs(est)/se,len(reps)-1) if se else np.nan)
def adjust(x):
    y=x.p.dropna().sort_values()
    x.loc[y.index,'q']=np.minimum.accumulate((y*len(y)/np.arange(1,len(y)+1)).values[::-1])[::-1].clip(0,1)
    return x
def check(x,msg):
    if not x:raise ValueError(msg)
def census(raw):
    a=raw[raw.population=='ALL'].copy().sort_values(['target','threshold'])
    a['R1']=a.sites_with_qualified_alt
    a['R2']=a.multi_alt_sites
    a['R3']=a.alt_qualified_total-a.R1-a.R2
    if not ((a.R1>=a.R2)&(a.R2>=a.R3)&(a.R3>=0)).all(): raise ValueError('Invalid SNV multiplicity')
    for _,g in a.groupby('target'):
        if g.threshold.duplicated().any() or (g[['R1','R2','R3']].diff()>0).any().any(): raise ValueError('Check threshold order or target duplication')
    return a

def run(src,out,rank,reich,arch,modern):
    from storage import Folder,sha as digest,receipt
    out.mkdir(parents=True,exist_ok=True)
    dst=out/'Source_Data';dst.mkdir(exist_ok=True)
    book={}
    def put(name,d):
        book[name]=d
        d.to_csv(dst/(name+'.csv'),index=False,float_format='%.12g',na_rep='NA')
    z=Folder(rank,'RankGradient')
    meta=z.meta
    source=Folder(src,'Source')
    rz=Folder(reich,'ReichCheck')
    rm=rz.meta
    check(not meta['partial'] and len(set(meta['run_chromosomes']))==22 and meta['baseline_verified'],'Partial or unverified scan')
    check(not rm['partial'] and rm['source_sha256']==meta['source_sha256']==source.meta['source_sha256'],'Mismatched sources')
    from architecture import build
    import architecture
    if receipt(arch,'Architecture').exists():
        prior_meta=Folder(arch,'Architecture').meta
        check(prior_meta['source_sha256']==rm['source_sha256'] and
              prior_meta['reich']==digest(receipt(reich,'ReichCheck')),
              'Architecture inputs changed. Refresh with allele3.sh architecture.')
        refresh=prior_meta['code']!=digest(Path(architecture.__file__))
    else:
        refresh=True
    if refresh:
        print('[allele3] Recomputing architecture from verified Source and Reich tables',flush=True)
        build(src,reich,arch)
    ar=Folder(arch,'Architecture').meta
    check(ar['source_sha256']==rm['source_sha256'] and ar['reich']==digest(receipt(reich,'ReichCheck')) and ar['code']==digest(Path(architecture.__file__)),'Refresh with allele3.sh architecture')
    inputs=[(src,'Source'),(rank,'RankGradient'),(reich,'ReichCheck'),(arch,'Architecture')]
    if receipt(modern,'Modern').exists():
        mo=Folder(modern,'Modern').meta
        check(mo['source_sha256']==rm['source_sha256'] and
              {'Modern.tsv','ModernBlocks.tsv'} <= set(mo['outputs']),'Refresh allele3.sh modern')
        inputs.append((modern,'Modern'))
    for folder,tag in inputs[3:]:
        for name in Folder(folder,tag).meta['outputs']:
            put(Path(name).stem,pd.read_table(folder/name))
    if 'Modern' in book:
        m=book['Modern']
        check(not m.empty and m['estimate'].eq('cross').any(), 'Missing cross-catalogue estimates')
        print('[allele3] Including validated Modern outputs from',modern,flush=True)
    put('AnalysisStatus',pd.read_table(source.open('analyses.tsv')))
    put('Inputs',pd.DataFrame([dict(file=receipt(f,tag).name,checksum=digest(receipt(f,tag))) for f,tag in inputs]))
    def read(k,src=False):
        if src:
            keys=[f for f in source.namelist() if Path(f).name==k+'.tsv']
            check(len(keys)==1,k)
            return pd.read_table(source.open(keys[0]))
        return pd.read_table((rz if k.startswith('Reich') else z).open(k+'.tsv'))
    # Use signed per-chromosome numerators. A paired contrast stores the
    # average of the two order-specific deltas rather than left minus right.
    b=read('GradientBlocks')
    g=read('GradientEstimates')
    key=['cohort','design','stratum','contrast','measure']
    rec=b.groupby(key)[['weight','numerator']].sum().reset_index().merge(g,on=key,validate='1:1',suffixes=('_raw',''))
    check(len(rec)==len(g) and (rec.weight_raw==rec.weight).all() and np.allclose(rec.numerator/rec.weight,rec.estimate,atol=1e-8),'Rank mismatch')
    cb=read('ContextBlocks')
    c=read('ContextEffects')
    ck=['design','comparison','measurement']
    v=cb.groupby(ck)[['left_sum','right_sum','weight']].sum().reset_index().merge(c,on=ck,validate='1:1',suffixes=('_raw',''))
    check(len(v)==len(c) and (v.weight_raw==v.weight).all() and np.allclose((v.left_sum-v.right_sum)/v.weight,v.estimate,atol=1e-8),'Context mismatch')
    check(read('Reconciliation').status.eq('verified').all(),'Legacy contrast discrepancy')
    cens=census(read('T1_scan_counts',True))[['target','threshold_kind','threshold','R1','R2','R3','alt_qualified_total']].copy()
    for key0 in ['R1','R2','R3']:
        cens[key0+'_retention_pct']=100*cens[key0]/cens.groupby('target')[key0].transform('first')
    check((cens[['R1','R2','R3']].sum(axis=1)==cens.alt_qualified_total).all(),'Census mismatch')
    put('S1_Census',cens)
    qc=read('GradientQC').groupby('metric',as_index=False).value.sum()
    put('S1_Eligibility',qc)
    coverage=json.loads(z.read('CurrentCoverage.json'))
    put('S1_Atlas',pd.DataFrame([{k:coverage[k] for k in ('atlas_SNV_positions','complete_triads','potential_substitutions','finite_PHRED')}]))
    pop=read('turnover_modern',True)
    pb=read('turnover_modern_blocks',True)
    for k,row in pop.set_index(['peer','fold','cut']).iterrows():
        v=pb.set_index(['peer','fold','cut']).sort_index().loc[k]
        for name in ['shared','same','opposite','gnomad_flip','allofus_flip']:
            check(row[name]==v[name].sum(),'Population mismatch')
    put('Fig1_Transfer',pop)
    put('Fig2_Gradient',g)
    cross=[]
    for co in ['gnomad','allofus']:
        for ds in ['clean','fine_AF','partner','five_mer','seven_mer','local_1Mb','mirror','both_AF']:
            sub=b[(b.design==ds)&(b.stratum=='all')&(b.cohort==co)]
            if co=='allofus' and ds=='both_AF':continue # identical sites by definition
            m,n=[sub[sub.measure==tag].set_index('chrom').sort_index() for tag in ['PHRED','unused_PHRED']]
            check(len(m)==22 and m[['weight','cells','n_left','n_right']].equals(n[['weight','cells','n_left','n_right']]),'Unequal opportunity')
            residual=m.numerator-n.numerator
            vals=[residual.sum()/m.weight.sum(),*((residual.sum()-residual)/(m.weight.sum()-m.weight))]
            cross.append(dict(cohort=co if ds!='both_AF' else 'joint',design=ds,weight=m.weight.sum(),focal=m.numerator.sum()/m.weight.sum(),
                unused=n.numerator.sum()/m.weight.sum(),no_chr6=residual.drop('chr6').sum()/m.weight.drop('chr6').sum(),**jack(vals)))
    put('Fig2_Residual',adjust(pd.DataFrame(cross)))
    put('Fig3_Context',c)
    put('Fig3_Peak',read('BalancePeak'))
    # Full panel is conditional on imputation, quality filters, and modern rank.
    a=pd.read_table(z.open('AncientLaterBases.tsv.gz'),compression='gzip')
    check(not a.duplicated(['chrom','pos','ref','base']).any(),'Duplicate later base')
    for epoch in ['oldest','early']:
        h=a[epoch+'_support'].notna()
        check((a.loc[h,epoch+'_support']==((a.loc[h,epoch+'_carriers']>=5)&(a.loc[h,epoch+'_regions']>=2))).all(),'Carrier support discrepancy')
    concord=a.support.eq('same_rank')
    ancient2=a['rank'].eq(2);ancient3=a['rank'].eq(3)
    req=['oldest_support','early_support','oldest_two_sources','early_two_sources']
    joint=a[req].eq(1).all(axis=1)
    sustained=joint & (a[['middle_carriers','recent_carriers','modern_carriers']]>=5).all(axis=1)
    a['joint']=joint;a['five_panels']=sustained
    non6=a.chrom.ne('chr6')
    counts=[]
    for label,mask in [('ALT2',ancient2),('shared_ALT2',ancient2&concord),('shared_ALT2_no6',ancient2&concord&non6),
                       ('regional_ALT2',ancient2&a.both_Western_ranks),('K2_shared_ALT2',ancient2&concord&(a.k==2)),
                       ('K3_shared_ALT2',ancient2&concord&(a.k==3)),('ALT3',ancient3),('shared_ALT3',ancient3&concord)]:
        v=a[mask]
        check(v[req].notna().all().all(),'Revisit missing support before computing fractions')
        counts.append(dict(panel=label,n=len(v),**{k:int(v[k].sum()) for k in req+['joint','five_panels']}))
    put('Fig4_Carriers',pd.DataFrame(counts))
    put('Fig4_ALT3',a[ancient3])
    put('Fig4_AncientMatched',read('AncientMatched'))
    put('Fig4_Epochs',read('HistoryStatus'))
    v=a[ancient2&concord].copy()
    sizes=[('oldest',143),('early',1691),('middle',5028),('recent',7029),('modern',503)]
    check(len(v)>0 and all((v[w+'_called']==n).all() for w,n in sizes),'Revisit fixed-size carrier design')
    curves=[];cont=[]
    for w,n in sizes:
        v['u_'+w]=(v[w+'_carriers']>=5).astype(float)
        v['s_'+w]=hypergeom.sf(4,n,v[w+'_carriers'].to_numpy(),143)
        for band,z0 in [('all',v),*v.groupby('band')]:
            curves.append(dict(epoch=w,AF_band=band,n_people=n,bases=len(z0),raw=z0['u_'+w].mean(),equal_n=z0['s_'+w].mean()))
        if w!='oldest':
            for tag in ['u_','s_']:
                diff=100*(v[tag+w]-v[tag+'oldest'])
                vals=[diff.mean(),*[diff[v.chrom!=ch].mean() for ch in sorted(v.chrom.unique())]]
                cont.append(dict(comparison=w+'_vs_oldest',design='observed' if tag=='u_' else 'standardized_143',
                                 **{k:val for k,val in jack(vals).items() if k!='p'}))
    put('Fig4_Rarefaction',pd.DataFrame(curves));put('Fig4_Change_pp',pd.DataFrame(cont))
    # Assay of exact nucleotide matches with published signals. Never use a nearby proxy.
    leads=pd.read_table(HERE.parent/'config/akbari479_hg38.tsv')
    check(len(leads)==479 and leads.strand.eq('+').all() and leads.pos38.notna().all() and not leads.duplicated(['chrom','pos38']).any(),'Reference')
    ann=leads.merge(a,how='left',left_on=['chrom','pos38','from_base','to_base'],right_on=['chrom','pos','ref','base'],validate='1:1')
    loci=read('turnover_loci',True)
    i=leads.merge(loci,left_on=['chrom','pos38'],right_on=['chrom','pos'],validate='1:1')
    i['match']=np.select([(i.from_base==i.ref)&(i.to_base==i.ALT2),(i.from_base==i.ref)&(i.to_base==i.ALT1)],['ALT2','ALT1'],default='unresolved')
    put('FigS2_Intersect',i)
    put('FigS2_Published',ann[list(leads)+['rank','support']])
    check(int((ann.rsid.eq('rs11630467') & ann['rank'].eq(2)).sum())==1 and (i.rsid.eq('rs11630467') & i.match.eq('ALT2')).any(),'Lead or rank changed. Review before plotting.')
    put('Fig4_CarrierBasis',a[['chrom','pos','ref','base','k','rank','AF','peer_AF','support','both_Western_ranks','band']+[
        k for k in a.columns if k.endswith(('_called','_carriers','_regions','_two_sources','_support'))]+['joint','five_panels']])
    put('FigS2_ExtraAllele',ann[ann['rank'].notna()])
    put('FigS2_Turnover',read('turnover_summary',True))
    put('FigS2_TemporalQC',read('TimeSupport'));put('FigS2_Time',read('TimeCurves'))
    put('FigS2_Flow',read('turnover_flow',True).query("chrom=='all'"))
    put('FigS2_Switches',loci[(loci.local_order==1)&loci.large_switch])
    put('S2_Arms',read('erv1_arms',True))
    put('S2_RegionDesign',read('turnover_design',True).query("design=='primary'").dropna(axis=1,how='all'))
    put('S2_Slopes',read('age_pairs',True).query("arm=='difference'"))
    # Archived Figure 3 window counts: recompute instead of copying the status flags.
    W=pd.concat([read('ReichWindows').assign(scope='HQ'),read('ReichOutsideHQ').assign(scope='outside_HQ_diagnostic')],ignore_index=True)
    M=read('ReichMarkers')
    check((W.n>=1).all() and (W.AC>=0).all() and (W.AC<=2*W.n).all() and np.allclose(50*W.AC/W.n,W.pct),'Published control discrepancy')
    M=M[['rsid','display','marker_status','file_abs_X']].copy()
    M['single_interval_abs_X']=M.rsid.map({'rs3891176':12.37,'rs8176746':10.44,'rs11803731':9.60})
    M['comparison']=np.where(M.single_interval_abs_X.isna(),'piecewise_not_comparable',np.where(M.file_abs_X.round(2)==M.single_interval_abs_X,'agrees','review'))
    put('S3_Controls',M);put('S3_Windows',W)
    benchmark=pd.read_table(HERE.parent/'config/akbari_fig3.tsv').merge(W[['rsid','bp','n','AC','scope']],on=['rsid','bp'],how='left',validate='1:1')
    benchmark['local_pct']=50*benchmark.AC/benchmark.n
    benchmark['absolute_error_pp']=(benchmark.local_pct-benchmark.figure3_approx_pct).abs()
    check(len(benchmark)==54 and benchmark.local_pct.notna().all() and benchmark.scope.eq('HQ').sum()==27,'Control windows or HQ scope changed')
    # Reweight the unsmoothed supplementary trace on the n of the project.
    # Use only the three complete broad periods. Do not extrapolate 9-10 kyr.
    control=W[(W.bp%1000==500)&(W.bp<8000)].groupby('bp').n.agg(['min','max'])
    check(len(control)==8 and (control['min']==control['max']).all(),'Control denominators differ')
    supp=pd.read_table(HERE.parent/'config/akbari_windows.tsv',keep_default_na=False)
    curve=supp[(supp.rsid=='rs11630467')&(supp.bp<8000)].copy()
    curve['project_n']=curve.bp.map(control['min'])
    curve['period']=np.select([curve.bp<2000,curve.bp<5000],['recent','middle'],default='early')
    points=[]
    case=ann[ann.rsid.eq('rs11630467')].iloc[0]
    for label in ['early','middle','recent']:
        ss=curve[curve.period==label]
        check(ss.project_n.sum()==case[label+'_called'] and not ss.bp.duplicated().any(),'Case window mismatch')
        figure=np.average(ss.published_approx_pct,weights=ss.project_n)
        observed=case[label+'_pct']
        points.append(dict(period=label,project_n=ss.project_n.sum(),project_pct=observed,
                           reweighted_supplement_pct=figure,difference_pp=observed-figure))
    put('FigS2_FrequencyCheck',pd.DataFrame(points))
    put('FigS2_WindowWeights',curve)
    put('FigS1_Comparison',benchmark)
    put('FigS1_Errors',benchmark.groupby('rsid',as_index=False).agg(windows=('absolute_error_pp','count'),mae_pp=('absolute_error_pp','mean'),max_error_pp=('absolute_error_pp','max')))
    put('S3_Panel',read('ReichStatus')[['ancient','modern','n_psam','in_10k','HQ_autosomal_rows','HQ_biallelic_SNVs','mapped_unique','n_pvar','rows','passing_finite_X','variants_absX_gt_5p45']])
    put('S3_Accounting',pd.DataFrame([dict(rank_rows=len(g),context_rows=len(c),rank_files=len(z.namelist()),baseline=len(read('Reconciliation')),
      excluded_multirow_markers=meta['incompatible_multirow_marker_count'],published_leads=len(leads),exact_later=len(ann[ann['rank'].notna()]),exact_in_joint=int((i.match=='ALT2').sum()))]))
    evidence(put,read,loci,leads,a,book,'ReichPairAudit.tsv' in rz.namelist())
    from article_plots import export_support,make_time_tables
    make_time_tables(dst,a,put)
    export_support(dst,put,read('S1_pca_points',True),'Modern' in book)
    z.close();source.close();rz.close()
    summarize(book,put,out)
    return book

def threshold_pairs(frame):
    """Denominator for comparing threshold crossings at equally testable sites."""
    x=frame.copy()
    for j in ('1','2'):
        flt=x.get('FILTER'+j,pd.Series('',index=x.index))
        score=x.get('X'+j,pd.Series(np.nan,index=x.index))
        x['pass'+j]=x['matches'+j].eq(1)&flt.isin(['PASS','.'])&np.isfinite(score)
        x['high'+j]=x['pass'+j]&(score.abs()>5.45)
    x['both_testable']=x.pass1&x.pass2
    x['category']=np.select([~x.both_testable,x.high1&x.high2,x.high1,x.high2],
                              ['not_jointly_testable','both','ALT1_only','ALT2_only'],default='neither')
    return x

def evidence(put,read,loci,leads,bases,book,paired):
    from scipy.stats import norm
    r=read('Reich479'); w=read('Reich479Windows'); ld=read('ReichLD')
    s=read('ReichStatus').iloc[0]
    ref=['panel_id','chrom','pos37','pos38','from_base','to_base','absX','s_percent']
    check(len(r)==len(leads)==len(r.merge(leads[ref],on=ref,validate='1:1')),'Lead identity changed')
    check(not w.duplicated(['panel_id','bp']).any() and set(w.bp)==set(range(500,9000,1000)),'Window coordinates')
    ok=w.dropna(subset=['n','AC']).copy()
    check((ok.n>0).all() and ok.AC.between(0,2*ok.n).all(),'Window counts')
    ok['mae']=(50*ok.AC/ok.n-ok.published_approx_pct).abs()
    agg=ok.groupby('panel_id').mae.agg(['size','mean'])
    est=r[r.match.eq('measured')].set_index('panel_id').sort_index()
    check(est.index.equals(agg.index) and agg['size'].eq(9).all() and np.allclose(agg['mean'],est.mae_pp,atol=1e-7),'Lead frequency discrepancy')
    def recent(low,high):
        v=ok[(ok.bp>=low)&(ok.bp<high)].groupby('panel_id')[['AC','n']].sum()
        return 50*v.AC/v.n
    delta=recent(0,2000)-recent(5000,8000)
    check(np.allclose(delta,est.unadjusted_change_pp,atol=1e-6),'Published sign audit failed')
    one=r.from_base.isin(list('ACGT')) & r.to_base.isin(list('ACGT'))
    hit=one & r.n_stats_same_pair.eq(1)
    agree=hit & ((r.file_X.abs()-r.absX).abs()<=.005001)
    check(not ld.duplicated(['chrom','pos38','REF','ALT']).any() and (ld.X.abs()>5.45).all(),'Invalid LD candidates')
    groups=['chrom','lead_pos37']
    check(ld.groupby(groups).lead.sum().eq(1).all() and ld.lead.sum()==s.LD_independent_loci,'LD ownership')
    qc=dict(reference=len(r),unique_nucleotide_pair=one.sum(),summary_matched=hit.sum(),rounded_X_agrees=agree.sum(),
        measured=len(est),windows=len(ok),mae_q25_pp=agg['mean'].quantile(.25),mae_median_pp=agg['mean'].median(),mae_q75_pp=agg['mean'].quantile(.75),
        mae_max_pp=agg['mean'].max(),increasing=(delta>0).sum(),decreasing=(delta<0).sum(),direction_agrees=(delta*est.s_percent>0).sum(),
        passing_records_gt_5p45=s.variants_absX_gt_5p45,ld_snvs=len(ld),ld_leads=ld.lead.sum(),eligible_published=ld.published_exact.sum(),
        exact_leads=(ld.lead&ld.published_exact).sum(),groups_including_published=ld[ld.published_exact].groupby(groups).ngroups,
        outside_HQ_controls=book['S3_Windows'].query("scope!='HQ'").rsid.nunique())
    put('Reich_QC',pd.DataFrame([qc]))
    put('Reich_Leads',r);put('Reich_Windows',w);put('Reich_LD',ld)
    for tag in ['ReichSentinelPVAR','ReichLDCounts','ReichDirections']:put(tag,read(tag))
    ks=['chrom','pos','ref','ALT1','ALT2']
    check(not loci.duplicated(ks[:2]).any() and (loci.ALT1!=loci.ALT2).all(),'Paired row keys')
    exact=bases.merge(ld,left_on=['chrom','pos','ref','base'],right_on=['chrom','pos38','REF','ALT'],validate='1:1')
    put('Reich_LaterBases',exact)
    h=[]
    for rank in ('ALT1','ALT2'):
        tmp=loci[ks].merge(ld,left_on=ks[:3]+[rank],right_on=['chrom','pos38','REF','ALT'],validate='1:1')
        h.append(tmp.assign(matched_rank=rank))
    h=pd.concat(h,ignore_index=True)
    masks=[]; outside=~((loci.chrom=='chr6')&loci.pos.between(25000000,35000000))
    for panel,sample in [('all',loci.pos>0),('ordered',loci.local_order.eq(1))]:
        for scope,mask in [('genome',loci.pos>0),('outside_MHC',outside),('no_chr6',loci.chrom!='chr6'),('MHC',~outside)]:
            u=loci[sample&mask]
            t0=h.merge(u[ks],on=ks,validate='m:1')
            masks.append(dict(panel=panel,scope=scope,n=len(u),records=len(t0),sites=t0.groupby(ks).ngroups,
                ALT2_hits=t0.matched_rank.eq('ALT2').sum(),both=t0.duplicated(ks).sum(),groups=t0.groupby(groups).ngroups))
    put('FigS3_Scopes',pd.DataFrame(masks));put('FigS3_Hits',h)
    q=loci[loci.local_order.eq(1)&outside].copy()
    for j in ['1','2']:
        q['d'+j]=q['recent_ALT'+j+'_pct']-q['early_ALT'+j+'_pct']
    q['net']=q.d1+q.d2;q['gap']=q.d2-q.d1
    check(np.allclose(q.gap,-q.swing_pp,atol=1e-6),'Gap direction')
    q['min_opposing']=np.where(q.d1*q.d2<0,np.minimum(q.d1.abs(),q.d2.abs()),0)
    q['screen']=(q.min_opposing>=5)&(q.net.abs()<=1)
    periods=['early','middle','recent']
    for epoch in periods:
        q[epoch+'_sum']=q[epoch+'_ALT1_pct']+q[epoch+'_ALT2_pct']
        q[epoch+'_share']=100*q[epoch+'_ALT2_pct']/q[epoch+'_sum'].where(q[epoch+'_sum']>0)
    total=q[[e+'_sum' for e in periods]]
    q['max_sum']=total.max(axis=1)
    q['sum_range']=q.max_sum-total.min(axis=1)
    q['both_monotone']=True
    for base in ['ALT1','ALT2']:
        early,mid,late=[q[e+'_'+base+'_pct'] for e in periods]
        q['both_monotone']&=(early-mid)*(mid-late)>0
    q['strict_shape']=q.screen & (q.max_sum<95) & (q.sum_range<=1) & q.both_monotone
    ceilings=[]
    for threshold in [None,99,95,90,80]:
        eligible=q if threshold is None else q[q.max_sum<threshold]
        v=eligible[eligible.screen]
        h3=v[v.sum_range<=1]
        ceilings.append(dict(max_sum_below_pct=threshold,n=len(eligible),endpoints=len(v),three_bins=len(h3),also_monotone=h3.both_monotone.sum()))
    put('FigS3_Ceiling',pd.DataFrame(ceilings))
    q['reversal']=q.early_gap_pp*q.recent_gap_pp<0
    q['ALT1_all']=q[['early_gap_pp','middle_gap_pp','recent_gap_pp']].max(axis=1)<0
    q['gap_se']=np.sqrt(q.swing_noise_pp2)
    q['gap_p']=2*norm.sf(q.gap.abs()/q.gap_se.where(q.gap_se>0))
    ordered=q.gap_p.fillna(1).sort_values()
    q['gap_Holm']=(ordered*np.arange(len(q),0,-1)).cummax().clip(upper=1)
    counts=[]
    for cut in [2,3,4,5,6,7,8,9,10]:
        v=q[q.min_opposing>=cut]
        for tol in [0.5,1,2,3]:
            b=v[v.net.abs()<=tol]
            counts.append(dict(min_change_pp=cut,max_net_pp=tol,n=len(q),opposing=len(v),retained=len(b),reversal=b.reversal.sum()))
    put('FigS3_Thresholds',pd.DataFrame(counts))
    regions=read('turnover_regions',True).merge(q[ks+['gap','screen']],on=ks,validate='m:1')
    check(not regions.duplicated(ks+['region']).any(),'Region duplicates')
    regions['omit_gap']=regions.omit_recent_pp-regions.omit_early_pp
    regions['concordant']=regions.omit_gap*regions.gap>0
    put('RegionChanges',regions)
    put('FigS3_RegionOmissions',regions[regions.screen])
    sensitivities=[]
    for lab in ['source','region','coverage_ge1','shotgun']:
        v=q[q.screen]; test=v[lab+'_recent_pp']-v[lab+'_early_pp']
        sensitivities.append(dict(design=lab,n=len(v),assessed=test.count(),concordant=(v.gap*test>0).sum()))
    v=regions[regions.screen]
    sensitivities.append(dict(design='omit_region',n=int(q.screen.sum())*regions.region.nunique(),assessed=v.omit_gap.count(),concordant=v.concordant.sum()))
    put('FigS3_Sensitivities',pd.DataFrame(sensitivities))
    h2=h[h.matched_rank.eq('ALT2')].drop(columns=['REF','ALT'])
    q=q.merge(h2,how='left',on=ks,validate='1:1')
    q['ALT2_hit']=q.matched_rank.eq('ALT2')
    if paired:
        extra=read('ReichPairAudit')
        check(len(extra)==len(loci) and len(extra.merge(loci[ks],on=ks,validate='1:1'))==len(loci),'Paired audit keys')
        put('Reich_PairAudit',extra)
        u=q.merge(extra,on=ks,validate='1:1')
        check((u.status=='verified').all() and np.allclose(u.net,u.sum_change_pp,atol=1e-6) and np.allclose(u.gap,u.gap_change_pp,atol=1e-6),'Paired audit mismatch')
        u=threshold_pairs(u)
        # The filtered LD list can omit monomorphic or incomplete variants.
        check((~u.ALT2_hit|u.high2).all(),'Inconsistent ALT2 summary and LD hit list. Check the mapping and summary release.')
        put('FigS3_PairedIntervals',u[u.screen])
        put('Reich_JointTests',u[ks+['pass1','pass2','high1','high2','both_testable','category']])
        put('Reich_Denom',u.groupby('category',as_index=False).size().rename(columns={'size':'n'}))
    put('FigS3_ThreePeriods',q[q.strict_shape].copy())
    put('FigS3_All',q);put('FigS3_Opposing',q[q.screen].copy());put('FigS3_ALT2',q[q.ALT2_hit].copy())

def summarize(B,put,out):
    rows=[]
    def add(topic,measure,value,unit='count'):
        rows.append(dict(topic=topic,measure=measure,value=value,unit=unit))
    for x in B['S1_Census'].groupby('target').head(1).itertuples():
        for rank in ('R1','R2','R3'):add('census',x.target+'_'+rank,getattr(x,rank))
    for x in B['Fig1_Transfer'].itertuples():
        add('rank_transfer',f'{x.peer}_fold_{x.fold}_AF_{x.cut}',x.replication_pct,'%')
    for x in B['Fig2_Residual'].query("design=='clean'").itertuples():
        for label in ['focal','unused','estimate']:add('impact',x.cohort+'_'+label,getattr(x,label),'AVI PHRED')
    for x in B['Fig2_Gradient'].query("stratum=='all' and measure=='PHRED' and design in ['three_ALT','paired']").itertuples():
        add('impact',x.cohort+'_'+x.design+'_'+x.contrast,x.estimate,'AVI PHRED')
    for x in B['Fig4_Change_pp'].query("comparison=='early_vs_oldest'").itertuples():add('detection',x.design,x.estimate,'pp')
    for x in B['Fig3_Context'].itertuples():
        if x.status=='supported':add('context',x.design+'_'+x.comparison+'_'+x.measurement,x.estimate,x.units)
    for x in B['Fig3_Peak'].itertuples():
        add('balance',x.anchor+'_'+x.measurement,x.q,'BH q')
    for x in B['Fig4_Carriers'].itertuples():
        add('carriers',x.panel+'_tested',x.n);add('carriers',x.panel+'_joint',x.joint)
    for x in B['FigS2_Turnover'].query("panel=='primary'").itertuples():add('order','switch_margin_'+str(x.margin_pp),x.n_switch)
    for x in B['FigS2_ExtraAllele'].itertuples():
        for e in ['oldest','early','middle','recent','modern']:
            add('published_ALT2',str(x.rsid)+'_'+e,getattr(x,e+'_pct'),'%')
    for k,v in B['Reich_QC'].iloc[0].items():add('QC',k,v,'pp' if k.endswith('_pp') else 'count')
    q=B['FigS3_All']; b=q[q.screen];h=B['FigS3_ALT2']
    t=B['FigS3_Scopes'].query("scope=='outside_MHC' and panel=='ordered'").iloc[0]
    for k,v in dict(eligible=len(q),opposing_5pp=(q.min_opposing>=5).sum(),within_1pp=len(b),no_reversal=(~b.reversal).sum(),
                   ALT1_all=b.ALT1_all.sum(),three_periods_under_95_monotone=q.strict_shape.sum(),gap_Holm_lt_05=(q.gap_Holm<.05).sum(),hits=t.records,ALT2_hits=len(h),joint=h.screen.sum()).items():
        add('paired_non_MHC',k,v)
    if 'FigS3_PairedIntervals' in B:
        add('paired_non_MHC','pointwise_sum_CI_within_1pp',B['FigS3_PairedIntervals']['sum_95CI_inside_1pp'].sum())
        add('selection','jointly_testable',B['Reich_JointTests'].both_testable.sum())
        for row in B['Reich_Denom'].itertuples():add('selection',row.category,row.n)
    for r in B['Architecture'].itertuples():
        unit='pp squared' if r.metric.startswith('mean_sq') else 'X' if r.metric.startswith('abs_X') else 'pp' if r.metric.endswith('_pp') else '%'
        add('architecture',r.panel+'_'+r.metric,r.estimate,unit)
    for r in B['Pooling'].itertuples():
        for col in ['observed','upper']:add('pooling',str(r.AC)+'_'+col,getattr(r,col)*100,'%')
    if 'Modern' in B:
        for r in B['Modern'].itertuples():add('modern',f'{r.peer}_{r.cut}_{r.estimate}',r.within_pct,'%')
    st=B['Stability'].query("panel=='screen' and ceiling==95 and margin_pp==1").iloc[0]
    add('precision','under95_95CI_within_1pp',st.inside95)
    add('precision','under95_halfwidth_under_1pp',st.precise95)
    for r in B['Regional'].itertuples():add('regional',r.panel+'_'+r.metric,r.estimate,'pp squared')
    for r in B['RankContribution'].itertuples():
        add('observed_order',r.group+'_'+r.metric,r.estimate,'%')
    for r in B['GeographicShare'].itertuples():
        if np.isfinite(r.share_pct):
            add('regional_share',f'{r.panel}_{r.period}_{r.floor}',r.share_pct,'%')
    flipped=int(B['TimeOrderSites'].order_class.eq('Both led').sum())
    add('time_order','both_led',flipped)
    for r in B['TimeOrder'].itertuples():
        for metric in ('sites','ALT1_leads','ties','ALT2_leads','ALT2_gt5pp'):
            add('time_order',r.period+'_'+metric,getattr(r,metric))
    for r in B['TimeBands'].itertuples():
        add('time_spectrum',r.role+'_'+r.period+'_median',r.median_pct,'%')
        add('time_spectrum',r.role+'_'+r.period+'_sites',r.sites)
    put('Main_Results',pd.DataFrame(rows))
    keys=['chrom','pos','ref','ALT1','ALT2']
    keep=keys+['RSID','ALT2_hit','screen','strict_shape','reversal']
    keep.extend([e+'_'+name for e in ['early','middle','recent'] for name in ['ALT1_pct','ALT2_pct','sum','share']])
    keep.extend(['d1','d2','net','gap','gap_se','gap_Holm','sum_range','X','lead_rsid','published_exact'])
    compact=q.loc[q.screen|q.ALT2_hit,keep].sort_values(['strict_shape','ALT2_hit','gap'],ascending=False)
    if 'Reich_PairAudit' in B:
        audit=B['Reich_PairAudit']
        fields=['sum_lo95','sum_hi95','sum_95CI_inside_1pp','FILTER1','X1','FILTER2','X2']
        compact=compact.merge(audit[keys+[k for k in fields if k in audit]],on=keys,validate='1:1',how='left')
    put('Paired_Sites',compact)
    for tag in ['Main_Results','Reich_QC','Paired_Sites']:B[tag].to_csv(out/(tag+'.tsv'),sep='\t',index=False,float_format='%.12g',na_rep='NA')
    qc=B['Reich_QC'].iloc[0]; a=B['Fig4_Carriers'].set_index('panel').loc['shared_ALT2']
    ar=B['Architecture'].query("metric=='within_share'").set_index('panel')
    p=ar.loc['primary']
    y=B['Pooling'].set_index('AC').loc['10']
    sel=B['Selection'].query("panel=='joint' and threshold==5.45").iloc[0]
    ge=B['Regional'].query("panel=='primary'").set_index('metric')
    rv=B['RankContribution'].query("group=='Same order'").set_index('metric')
    same=rv.loc['share_of_all_composition']
    loss=rv.loc['composition_within_group']
    rv=B['GeographicShare'].query("period=='early_recent' and floor==.01").set_index('panel')
    xr=rv.at['primary','share_pct']
    omit=rv.loc[rv.index.str.startswith('omit_'),'share_pct']
    modern_note='The weighted modern analysis is included in Modern.tsv.'
    if 'Modern' not in B:
        modern_note=('Weighted modern analysis unavailable. This report uses Fig1_Transfer for population rank reversals. '
                     'Check main/modern/ModernRun.json and jobs/ logs. To add the weighted analysis, run ./allele3.sh modern and then ./allele3.paper.sh run after the job finishes.')
        print('[allele3] WARNING:',modern_note,flush=True)
    text=f"""# Allele3 | Spectrum and temporal change

## Five periods with fixed allele labels

At {flipped:,} of {len(q):,} non-MHC sites ({100*flipped/len(q):.2f}%), each of ALT1 and ALT2 was more frequent in at least one period. The waterfall follows those positions. With modern catalogue ranks held fixed, ALT2 led at {', '.join(map(str,B['TimeOrder'].ALT2_leads))} sites in order from 8–10 kyr BP to the present-day comparison. The samples differ in size and composition. TimeRarefaction.csv tests sensitivity to the number of sampled chromosome copies.

FigS4 uses a matched set for ALT1 and ALT2. REF is directly counted at selected published controls and ALT3 has its own measured panel. The four columns have separate denominators. The unused substitution in the two-ALT score analysis has no observed ALT3 in the focal catalogue.

## Three periods with adjustment

At {int(same.n):,} of {int(p.n):,} sites the same alternative led in all three bins. They represent {100*same.n/p.n:.2f}% of this panel and contributed {same.estimate:.2f}% (95% CI {same.lo:.2f}–{same.hi:.2f}%) of the composition term. Within this subset, merging removed {loss.estimate:.2f}% of standardized squared change. For example, two frequencies can move in opposite directions without crossing. Their sum can then stay nearly constant. The denominator is a standardized squared-change statistic. See RankContribution.tsv.

The corresponding full-interval cross-region composition share was {xr:.2f}% across all eligible sites ({omit.min():.2f}–{omit.max():.2f}% omitting one region at a time). This is an internal check using the same regional samples. A missing ratio denotes signed components incompatible with a nonnegative share.

{modern_note}

At rarer ALT count 10, {int(y.pool_only):,} of {int(y.n):,} gnomAD pairs were found together only after pooling groups ({100*y.observed:.2f}%, random placement upper expectation {100*y.upper:.2f}%).

Combining the two ALT frequencies removed {p.estimate:.2f}% (chromosome jackknife 95% CI {p.lo:.2f}–{p.hi:.2f}%) of standardized squared temporal change at {p.n:,} ordered non-MHC sites. The estimate was {ar.loc['floor_0.05'].estimate:.2f}% at a 5% floor and {ar.loc['no_screen'].estimate:.2f}% after removing screened examples. These contrasts include population turnover and imputation effects.

Across regions, the average cross-product of changes in the ALT2 minus ALT1 frequency gap was {ge.loc['first'].estimate:.2f} pp² in the first interval and {ge.loc['second'].estimate:.2f} pp² in the second. Ancestry and period lengths differ.\n\nOf {int(sel.n):,} jointly testable sites, only ALT1 crossed the published threshold at {int(sel.ALT1_only)} and only ALT2 at {int(sel.ALT2_only)}. Neither rank shows convincing enrichment. The selection statistics and dated frequencies use shared data.

## Endpoint precision

Of {int(q.screen.sum())} screened pairs, {B['Examples19']['sum_95CI_inside_1pp'].sum()} had a pointwise 95% interval inside ±1 percentage point. Below a 95% ceiling, {int(st.inside95)} of {int(st.n)} qualified. The number with sufficient precision even at zero change was {int(st.precise95)}. This comparison cannot establish stability over the full period.

## Two alternatives at one coordinate

Of {len(q):,} regional rank-concordant pairs outside the extended MHC, {(q.min_opposing>=5).sum()} moved in opposite directions by at least five percentage points each from 5–8 to 0–2 kyr BP. The sum of marginal frequencies changed by at most one point at {len(b)} sites. {(~b.reversal).sum()} retained the same endpoint order. This exploratory screen does not establish an invariant sum, selection or ancestry-adjusted change.

Requiring all three periods to fall within one point, both alternatives to move monotonically and the sum to remain below 95% left {q.strict_shape.sum()} positions. See FigS3_ThreePeriods and FigS3_Ceiling. The additional filters are post hoc.

The high-statistic SNV list matched {t.records} records, including {len(h)} ALT2 records. {h.screen.sum()} also met the opposing-change screen. Missing records do not indicate a null test. See FigS3_ALT2, FigS3_Thresholds and FigS3_Sensitivities.

## Shared-data checks

Of {qc.reference:.0f} published leads, {qc.summary_matched:.0f} matched one summary pair and {qc.measured:.0f} supplied nine windows. Median per-lead absolute frequency error averaged over windows was {qc.mae_median_pp:.4f} percentage points. Pruning with 503 comparators returned {qc.ld_leads:.0f} leads including {qc.exact_leads:.0f} exact matches. These checks do not refit the selection model.

## Other results

{a.joint:,} of {a.n:,} rank-concordant ALT2 bases met the joint early support criteria. Main_Results.tsv contains census, order, predicted impact, genomic context and temporal results. Source_Data/ contains the estimates, definitions, sensitivity tables and input checksums.
"""
    text+='\n## Reading Paired_Sites.tsv\n\nThe rows are the union of the opposing-change screen and the ALT2 matches. Coordinates use GRCh38. RSID and X refer only to an ALT2 hit in the LD list. Missing values are unavailable. The early, middle and recent bins are 5–8, 2–5 and 0–2 kyr BP. Sum is the total of the two marginal frequencies (%) and share is 100 × ALT2 / sum. Changes d1, d2, net and gap are in percentage points and use recent minus early. Net = d1 + d2 and gap = d2 − d1. Strict_shape additionally requires a sum below 95%, a three-bin range ≤1 pp and both trajectories monotonic.\n'
    chosen=q[q.strict_shape & q.ALT2_hit]
    for row in chosen.itertuples():
        text+=f"\n{row.RSID} | {row.ALT1} {row.early_ALT1_pct:.2f}% to {row.recent_ALT1_pct:.2f}%, {row.ALT2} {row.early_ALT2_pct:.2f}% to {row.recent_ALT2_pct:.2f}%, three-period range of the sum {row.sum_range:.2f} pp.\n\n"
    text+=('Paired intervals are in FigS3_PairedIntervals.csv. They are pointwise and conditional on the sampled panel.' if 'Reich_PairAudit' in B else 'The optional paired PGEN covariance audit was unavailable. The observed sum is descriptive.')
    if 'Reich_Denom' in B:
        counts=B['Reich_Denom'].set_index('category').n.to_dict()
        text+=f"\n\nBoth alleles were tested at {int(B['Reich_JointTests'].both_testable.sum()):,} pairs. Among them, only ALT1 crossed |X| > 5.45 at {counts.get('ALT1_only',0)} sites, only ALT2 at {counts.get('ALT2_only',0)}, and both at {counts.get('both',0)}. These pre-pruning record counts remain LD-correlated."
    (out/'Results.md').write_text(text+'\n',encoding='utf-8')

def main():
    import fcntl
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',nargs='?',default='paper',choices=['paper','run'])
    p.add_argument('--analysis-root',type=Path,default=os.getenv('ALLELE_ANALYSIS_ROOT'))
    p.add_argument('--cores',type=int,default=1)
    for k in ['rank','source','reich','out']:p.add_argument('--'+k,type=Path)
    args=p.parse_args()
    if not args.analysis_root:p.error('Set --analysis-root or use allele3.env')
    root=args.analysis_root.resolve();base=root/'main/rank_gradient';base.mkdir(exist_ok=True,parents=True)
    lock=(base/'analysis.lock').open('a')
    fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    src=args.source or base/'source'
    rank=args.rank or base/'results'
    reich=args.reich or base/'reich'
    out=args.out or root/'paper'
    out.mkdir(parents=True,exist_ok=True)
    if (out/'main').exists() or (out/'Source_Data.zip').exists():raise ValueError(f'Older publication files in {out}. Choose a clean --out or move that directory aside before reporting.')
    with tempfile.TemporaryDirectory(dir=out,prefix='.article-') as t0:
        tmp=Path(t0)
        book=run(src,tmp,rank,reich,root/'main/architecture',root/'main/modern')
        from article_plots import plot,PANELS,TIME_PANELS
        plots=tmp/'Figures';plots.mkdir();plot(tmp/'Source_Data',plots)
        check({p.stem for p in plots.glob('*.png')}==set(PANELS)|set(TIME_PANELS),'Missing figures')
        for name in ['Architecture','Examples19','Selection','Stability','Pooling','Geometry','Modern','Regional','RegionalPartition','RankContribution','GeographicShare']:
            if name in book:book[name].to_csv(tmp/(name+'.tsv'),sep='\t',index=False,float_format='%.12g',na_rep='NA')
        filelist=sorted(str(p.relative_to(tmp)) for p in tmp.rglob('*') if p.is_file())
        check(all((tmp/k).stat().st_size>0 for k in filelist),'Empty output')
        prior=out/'Files.txt'
        if prior.exists():
            for k in set(prior.read_text().splitlines())-set(filelist):
                f=out/k
                if f.is_file() and f.resolve().is_relative_to(out.resolve()) and f.suffix in ['.csv','.tsv','.png']:
                    backup=out.parent/'archive'/'retired'
                    backup.mkdir(parents=True,exist_ok=True)
                    os.replace(f,backup/(str(os.stat(f).st_mtime_ns)+'_'+f.name))
        for k in filelist:
            (out/k).parent.mkdir(parents=True,exist_ok=True)
            os.replace(tmp/k,out/k)
        prior.write_text('\n'.join(filelist)+'\n')
    print((out/'Results.md').read_text())
    print('Complete',out)
if __name__=='__main__':main()
