"""Modern AF–impact spectrum, temporal support and fixed-panel temporal contrasts."""
import rank_analysis as ra
import turnover
import csv, json, os, subprocess, tempfile, hashlib, shutil, math
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from collections import Counter, defaultdict
from types import SimpleNamespace
import pandas as pd
import numpy as np
from scipy.stats import t as student
from integrated_modules import HERE,publish,CHRS,locked
from research_common import atomic_json

def save(x,p):
    pd.DataFrame(x).to_csv(p,sep='\t',index=False,na_rep='NA',float_format='%.12g')

def signature(paths):
    return [(str(p.resolve()),p.stat().st_size,p.stat().st_mtime_ns) for p in paths]

def modern(results,stage,workers):
    from cross_cohort_anchor import sources
    from avi_scan import resolve_vcf
    summary=Path(os.environ['ALLELE_SUMMARY_STORE'])
    atlas=Path(os.environ['ALLELE_ATLAS_DIR'])
    selected=CHRS.copy()
    for x in ('chrX','chrY'):
        try:resolve_vcf(atlas,x)
        except ValueError:continue
        # Separate sex chromosome estimates, never pooled into the autosomal curves.
        if all(any((summary/t/'shards').glob(x+'.*')) for t in ('gnomad','allofus')):selected.append(x)
    gn,ao=[sources(summary,name,'ALL',selected) for name in ('gnomad','allofus')]
    cap=int(os.getenv('ALLELE_PANEL_CAP','12000'))
    cap2=int(os.getenv('ALLELE_PANEL_CAP_K2',os.getenv('ALLELE_PANEL_CAP','36000')))
    if cap<1 or cap2<1:raise ValueError('Panel caps must be positive')
    cache=results/'.spectrum_cache'
    cache.mkdir(exist_ok=True)
    prog=stage/'stream'
    subprocess.run(['bash',str(Path(__file__).resolve().parents[2]/'0f/0os.sh'),'--zlib-cxx',os.getenv('CXX') or shutil.which('/usr/bin/g++') or 'g++','-std=c++17','-O3',str(HERE/'spectrum_stream.cpp'),'-o',str(prog)],check=True)
    digest=hashlib.sha256(b''.join((HERE/f).read_bytes() for f in ('spectrum_stream.cpp','avi_stream.cpp','rank_cells.hpp','../../0f/allele_frequency.hpp'))).hexdigest()
    def task(c):
        p=cache/c;inputs=[gn[c],ao[c],resolve_vcf(atlas,c)]
        req=dict(inputs=[list(s) for s in signature(inputs)],cap=cap,cap2=cap2,code=digest)
        names=['bins.tsv','panel.tsv','qc.tsv','rank_cells.tsv','anchor_cells.tsv','same_cells.tsv']
        if os.getenv('ALLELE_REPLACE')!='TRUE' and (p/'complete.json').is_file():
            receipt=json.loads((p/'complete.json').read_text())
            if receipt['request']==req and all((p/n).is_file() and hashlib.sha256((p/n).read_bytes()).hexdigest()==receipt['hash'][n] for n in names):
                print('[spectrum] reuse',c,flush=True);return p
        with tempfile.TemporaryDirectory(dir=cache) as d:
            tmp=Path(d)/c;tmp.mkdir()
            subprocess.run([prog,c,*inputs,tmp,str(cap),str(cap2)],check=True)
            if [list(s) for s in signature(inputs)]!=req['inputs']:raise RuntimeError('Input changed during scan '+c)
            atomic_json(tmp/'complete.json',dict(request=req,hash={n:hashlib.sha256((tmp/n).read_bytes()).hexdigest() for n in names}))
            publish(tmp,p)
        print('[spectrum] completed',c,flush=True);return p
    with ThreadPoolExecutor(max_workers=min(20,workers)) as pool:
        paths=list(pool.map(task,selected))
    prog.unlink()
    a=pd.concat([pd.read_table(p/'bins.tsv') for p in paths])
    a['scope']=np.where(a.chrom.isin(CHRS),'autosomes',a.chrom)
    save(a,stage/'chromosome_bins.tsv.gz')
    save(pd.concat([pd.read_table(p/'qc.tsv') for p in paths]),stage/'spectrum_qc.tsv')
    save(aggregate(a),stage/'af_avi.tsv')
    save(standardized(a),stage/'af_contrasts.tsv')
    atomic_json(stage/'chromosomes.json',{p.name:json.loads((p/'complete.json').read_text()) for p in paths})
    ra.modern(paths,stage)
    return paths

def aggregate(a):
    # Estimate the AF-specific marginal mean. Leave out one entire chromosome.
    cuts=[0,1e-6,3e-6,1e-5,3e-5,.0001,.0003,.001,.003,.01,.03,.10,.30,.50,1.]
    rows=[]
    for (scope,group,r,b),z in a.groupby(['scope','cohort','rank','bin']):
        v=z.groupby('chrom')[['n','scored','high','logaf','sum','sq']].sum()
        n,ns,high,logs,s,ss=v.sum()
        mean=s/ns if ns else np.nan
        delete=(s-v['sum'])/(ns-v.scored).replace(0,np.nan)
        delete=delete[v.scored>0].dropna()
        k=len(delete)
        half=student.ppf(.975,k-1)*delete.std(ddof=0)*np.sqrt(k-1) if k>=3 else np.nan
        rows.append(dict(scope=scope,cohort=group,rank=int(r),bin=int(b),lower=cuts[int(b)],upper=cuts[int(b)+1],geo_af=10**(logs/ns) if ns else np.nan,reported=int(n),
            scored=int(ns),mean_PHRED=mean,ci_low=mean-half,ci_high=mean+half,high_fraction=high/ns if ns else np.nan,
            chromosomes=k,sd=np.sqrt(max(0.,ss/ns-mean**2)) if ns else np.nan))
    return rows

def standardized(a):
    """Compare ranks where chromosome, substitution and AF band overlap."""
    out=[]
    g=a[(a.scope=='autosomes')&(a.scored>0)].groupby(['cohort','rank','bin','chrom','substitution'])[['sum','scored']].sum().reset_index()
    for cohort,x in g.groupby('cohort'):
        key=['bin','chrom','substitution']
        for rank in (2,3):
            z=x[x['rank']==rank].merge(x[x['rank']==1],on=key,suffixes=('_late','_first'))
            z['weight']=np.minimum(z.scored_late,z.scored_first)
            z['num']=z.weight*(z.sum_late/z.scored_late-z.sum_first/z.scored_first)
            for band,u in [('all',z),*list(z.groupby('bin'))]:
                if u.empty:continue
                b=u.groupby('chrom')[['weight','num']].sum()
                n,v=b.sum();k=len(b)
                delete=(v-b.num)/(n-b.weight) if k>1 else None
                half=student.ppf(.975,k-1)*np.std(delete)*np.sqrt(k-1) if k>=3 else np.nan
                out.append(dict(cohort=cohort,contrast=f'ALT{rank}_minus_ALT1',bin=band,matched_weight=int(n),
                                cells=len(u),chromosomes=k,estimate=v/n,ci_low=v/n-half,ci_high=v/n+half))
    return out or [dict(cohort='none',contrast='no overlapping frequency support',estimate=None)]

def targets(paths):
    for path in paths:
        with (path/'panel.tsv').open() as handle:
            for s in csv.DictReader(handle,delimiter='\t'):
                k=int(s['k']);ch=s['chrom'].removeprefix('chr');pos=int(s['pos'])
                alts=[s[f'b{i}'] for i in range(1,k+1)]
                counts={a:(int(s[f'ac{i}']),int(s[f'an{i}'])) for i,a in enumerate(alts,1)}
                yield dict(site_id=f"{ch}:{pos}:{s['ref']}",chrom=ch,pos=pos,ref=s['ref'],context=s['context'],alts=','.join(alts),
                    avi_by_base={a:float(s[f'avi{i}']) if s[f'avi{i}']!='NA' else None for i,a in enumerate(alts,1)},
                    primary_alt=alts[0],secondary_alt=alts[1] if k>1 else None,_counts=counts,
                    family='autosomal',group='case',partition=s['agree'],locus_n_alt_ac5=k)

def record_model(people,y,coords,label,n_loci,**more):
    from allele_measurement import stats_linear_model
    fit=stats_linear_model(people,y,pcs=coords)
    fit.pop('included_sample_ids',None)
    return dict(contrast=label,loci=n_loci,**more,**fit)

def decomposition(results,stage,samples,coords):
    roots=list((results/'herv_enrichment').rglob('*joint_person_statistics.tsv.gz'))
    roots=[p for p in roots if not any(part.startswith('.') for part in p.relative_to(results).parts)]
    if not roots:return 'person-level HERV table unavailable'
    p=min(roots,key=lambda p:len(p.parts))
    people={s['sample_id']:s for s in samples if s['age_scope']=='primary_ancient'}
    tab=[]
    with __import__('gzip').open(p,'rt') as f:
        for s in csv.DictReader(f,delimiter='\t'):
            if (s['family'],s['partition'],s['role'],s['membership_scope'],s['formal_model_eligible'])==('ERV1','tail','secondary','nonoverlap_main','1'):
                if s['sample_id'] not in people:raise ValueError('Mismatch with HERV sample set')
                tab.append(s)
    if not tab:return 'no eligible ERV1 tail people'
    if len({s['sample_id'] for s in tab})!=len(tab):raise ValueError('Duplicate person in ERV1 panel')
    subjects=[people[s['sample_id']] for s in tab]
    if len({s['n_fixed_pairs'] for s in tab})!=1:raise ValueError('Changing ERV1 panel size')
    out=[]
    for label in ('case_mean','control_mean','paired_difference'):
        y=np.array([float(s[label]) for s in tab])
        for age in (10000,8000,6000):
            use=[i for i,s in enumerate(subjects) if s['age_bp']<=age]
            out.append(record_model([subjects[i] for i in use],y[use],coords,label,int(tab[0]['n_fixed_pairs']),max_age=age))
    for a,b,d in zip(out[:3],out[3:6],out[6:]):
        if all(x['status']=='estimated' for x in (a,b,d)) and abs(a['estimate']-b['estimate']-d['estimate'])>1e-9:
            raise ValueError('The marginal estimates do not reconcile with the paired estimate')
    save(out,stage/'erv1_arms.tsv')
    return 'complete'

def panel_analysis(stage,selected,prefix,samples,coords,results,reader=None):
    import chronology as ct
    people,cells=ct.joint_sample_cells(samples,SimpleNamespace())
    groups={i:cells.get(('all',i),np.array([],int)) for i in range(10)}
    if min(map(len,groups.values()))<20:return 'fewer than 20 people in at least one epoch'
    inds=[i for i,s in enumerate(people) if s['age_scope']=='primary_ancient' and s['formal']]
    ss=[people[i] for i in inds];n=len(ss)
    # A frozen complete subset gives an identical locus denominator per person.
    # Keep the broader 90%-per-epoch panel for descriptive estimates only.
    rr={'primary':1,'secondary':2,'additional':3}
    calls=Counter(); epochs=defaultdict(list);bucket=defaultdict(list)
    bysite=defaultdict(dict)
    matrix=[];names=[]; native=set(); scores=[]; extras=[]
    if reader is None:
        reader=ct.iter_pgen_chunks(str(prefix)+'.pgen',len(samples),selected,64,pvar_path=ct.panel_pvar(prefix)) if selected else []
    for start,values,_ in reader:
        for j,y in enumerate(values):
            r=selected[start+j];rank=rr[r['role']];ch=str(r['chrom']);k=int(r['locus_n_alt_ac5'])
            agree=int(r['partition']);calls[rank,'HQ']+=1
            if min((y[g]>=0).mean() for g in groups.values())<.9:continue
            calls[rank,'fixed90']+=1
            means=[np.mean(y[g][y[g]>=0])*.5 for g in groups.values()]
            epochkey=(ch,k,rank,agree)
            epochs[epochkey].append(means)
            if (y[inds]<0).any():continue
            calls[rank,'complete']+=1
            af=r['modern_af']
            key=(ch,r['ref']+r['allele'],math.floor(4*math.log2(af)))
            idx=len(matrix);bucket[key,rank].append(idx)
            bysite[r['site_id']][rank]=idx
            if r.get('counting_scope')=='native_joint_nucleotide_count':native.add(idx)
            scores.append(r.get('avi'))
            names.append((rank,ch,agree,k,af))
            extras.append((r['ref']+r['allele'],r.get('context','NNN'),r['site_id']))
            matrix.append(np.asarray(y[inds],dtype=np.float32)*.5)
    rows=[]
    for (ch,k,rank,agree),x in sorted(epochs.items()):
        for i,v in enumerate(np.mean(x,axis=0)):
            rows.append(dict(chrom=ch,k=k,rank=rank,agree=agree,epoch=i,n_people=len(groups[i]),loci=len(x),af=v))
    if rows:save(rows,stage/'epoch_rank.tsv')
    out=[]
    def estimate(a,b,label):
        if not a:return
        def collect(seq):
            blocks=defaultdict(list)
            for ix in seq:blocks[names[ix][1]].append(ix)
            return {ch:sum((matrix[i].astype(float) for i in ix),np.zeros(n)) for ch,ix in blocks.items()}
        x=collect(a);z=collect(b)
        for ch,v in z.items():x[ch]-=v
        total=sum(x.values());y=total/len(a)
        fit=record_model(ss,y,coords,label,len(a),chromosomes=len(x),modern_AF_left=np.mean([names[i][4] for i in a]),
                         modern_AF_right=np.mean([names[i][4] for i in b]) if b else None)
        if len(x)>=3 and fit['status']=='estimated':
            # All genotypes complete. Same HC3 design, hence a linear map for slopes.
            den=Counter(names[i][1] for i in a)
            slopes=[record_model(ss,(total-v)/(len(a)-den[ch]),coords,label,0)['estimate'] for ch,v in x.items()]
            if None not in slopes:
                h=np.std(slopes)*np.sqrt(len(x)-1)*student.ppf(.975,len(x)-1)
                fit.update(chr_low=fit['estimate']-h,chr_high=fit['estimate']+h)
        out.append(fit)
    for r in (1,2,3):
        for mode in ('all','shared_order','multi'):
            a=[i for i,(rank,ch,agree,k,af) in enumerate(names) if rank==r and (mode=='all' or (mode=='shared_order' and agree) or (mode=='multi' and k>1))]
            estimate(a,[],f'ALT{r}_{mode}')
        # Contemporary AVI stratification of the exact same ancient panel.
        # Concordant chromosome, substitution and modern AF bands. No age-based selection.
        a=[];b=[]
        for key,rank in sorted(bucket):
            if rank!=r:continue
            ix=[i for i in bucket[key,r] if scores[i] is not None]
            hi=sorted([i for i in ix if scores[i]>=10],key=lambda i:names[i][4])
            lo=sorted([i for i in ix if scores[i]<10],key=lambda i:names[i][4])
            m=min(len(hi),len(lo))
            if m:
                a.extend([hi[int((j+.5)*len(hi)/m)] for j in range(m)])
                b.extend([lo[int((j+.5)*len(lo)/m)] for j in range(m)])
        estimate(a,b,f'ALT{r}_AVI_high_minus_low_AF_matched')
        if r==1:continue
        same=[v for v in bysite.values() if r in v and 1 in v]
        calls[r,'same_locus_with_ALT1']=len(same)
        estimate([v[r] for v in same],[v[1] for v in same],f'ALT{r}_minus_ALT1_same_site')
        joint=[v for v in same if v[r] in native and v[1] in native]
        calls[r,'joint_native_with_ALT1']=len(joint)
        estimate([v[r] for v in joint],[v[1] for v in joint],f'ALT{r}_minus_ALT1_native_joint')
        for agree_only in (False,True):
            a=[];b=[]
            for key,rank in sorted(bucket):
                if rank!=r:continue
                def subset(ix):return sorted([i for i in ix if not agree_only or names[i][2]],key=lambda i:names[i][4])
                l=subset(bucket[key,r]);u=subset(bucket.get((key,1),[]))
                m=min(len(l),len(u))
                if m:
                    def spread(v):return [v[int((j+.5)*len(v)/m)] for j in range(m)]
                    a.extend(spread(l));b.extend(spread(u))
            estimate(a,b,f'ALT{r}_minus_ALT1_AF_matched'+('_shared' if agree_only else ''))
    ra.temporal(stage,ss,coords,names,matrix,extras)
    if out:
        from allele_measurement import stats_adjust_fdr
        stats_adjust_fdr(out);save(out,stage/'age_models.tsv')
    save([dict(rank=r,stage=k,n=calls[r,k]) for r in range(1,4) for k in ['HQ','fixed90','complete','same_locus_with_ALT1','joint_native_with_ALT1'] if r!=1 or not k.endswith('_with_ALT1')],stage/'age_support.tsv')
    return 'estimated' if any(v['status']=='estimated' for v in out) else 'insufficient complete panel support'

def ancient(results,stage,paths,workers):
    import chronology as ct
    from pca import frame_read_scores,frame_current_identity
    env=os.environ
    prefix=env['PCA3D_PGEN_PREFIX'];meta=env['ALLELE_METADATA']
    hq=env['PCA3D_HQ_VARIANTS'];coord=env['ALLELE_COORDINATES'];basis=env['PCA3D_REUSE_BASIS']
    chain=[env[x] for x in ('ALLELE_FASTA','ALLELE_FASTA37','ALLELE_CHAIN38TO37','ALLELE_CHAIN37TO38')]
    required=[meta,hq,coord,prefix+'.pgen',prefix+'.psam',*chain]
    if not all(Path(p).is_file() for p in required):return dict(age='missing inputs',missing=[p for p in required if not Path(p).is_file()])
    samples,_=ct.allele_load_samples(meta,prefix+'.psam',1000,10000)
    coords,_,audit=frame_read_scores(coord,10,basis_dir=basis)
    if frame_current_identity(meta,audit.get('metadata_recorded'))['metadata_verification']!='verified':
        raise ValueError('Shared-PC sample metadata could not be verified')
    people,_=ct.joint_sample_cells(samples,SimpleNamespace())
    arms=decomposition(results,stage,people,coords)
    selected=[];qc=Counter();capture=ra.Capture()
    pvar=ct.panel_pvar(prefix)
    print('[turnover] index GRCh38 and examine matching population rows',flush=True)
    scanpaths,flow=turnover.scan(results,stage,pvar,workers)
    with ct.GenomeMapper(*chain) as mapper:
        mapped=ct.map_targets(targets(paths),mapper)
        census=ct.map_targets(turnover.targets(scanpaths),mapper)
    panel=ct.index_panel(mapped+census,pvar,hq)
    pairs=turnover.plans(census,panel,flow)
    del census
    print('[turnover]',len(pairs),'positions with two HQ alternatives',flush=True)
    turnover.analyse(stage,people,coords,pairs,turnover.draw_pgen(prefix,len(samples),pairs),flow)
    del pairs
    # Batch to cap temporary audit size. All same-position companion rows stay together.
    for i in range(0,len(mapped),20000):
        plans,notes=ct.allele_catalog_contrasts(mapped[i:i+20000],panel)
        score_map={t['site_id']:t['avi_by_base'] for t in mapped[i:i+20000]}
        contexts={t['site_id']:t['context'] for t in mapped[i:i+20000]}
        capture.add(notes,contexts)
        for e in plans:
            e['avi']=score_map[e['site_id']][e['allele']]
            e['context']=contexts[e['site_id']]
        selected.extend(plans)
        for e in notes:
            if e['role']!='REF':qc[e['role'],e['mapping_status'],e['panel_status']]+=1
    del panel,mapped
    capture.finish(stage)
    del capture
    save([dict(role=a,mapping=b,status=c,n=d) for (a,b,c),d in sorted(qc.items())],stage/'age_audit.tsv')
    selected.sort(key=lambda x:x['pvar_index'])
    age=panel_analysis(stage,selected,prefix,samples,coords,results)
    return dict(age=age,erv1=arms,ancient_inputs=signature([Path(x) for x in required]+[Path(ct.panel_pvar(prefix))]))

def run(results,workers):
    with tempfile.TemporaryDirectory(dir=results) as root:
        stage=Path(root)/'spectrum';stage.mkdir()
        paths=modern(results,stage,workers)
        status=ancient(results,stage,paths,workers)
        ra.sensitivity_checks(stage)
        if status.get('age')!='estimated' and os.getenv('ALLELE_ALLOW_MISSING_AGE','FALSE')!='TRUE':
            raise RuntimeError('Cannot replace a full temporal analysis. Check ancient inputs: '+str(status))
        if not (stage/'rank_effects.tsv').is_file() or 'cohort' not in pd.read_table(stage/'rank_effects.tsv',nrows=1):
            raise RuntimeError('No context-matched modern contrasts. Check Atlas reference continuity.')
        if status.get('age')=='estimated':
            for k in turnover.OUTPUTS:
                if not (stage/(k+'.tsv')).is_file():raise ValueError('Turnover table missing '+k)
        checks={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in stage.glob('*.tsv')}
        atomic_json(stage/'workflow.json',dict(status='complete',version=ra.VERSION,hashes=checks,**status,source='chr summaries, merged Atlas and dated PGEN',
            sampling='deterministic reservoirs per autosome and multiplicity, gnomAD every positive ALT AC>=5, no AF ties. See chromosomes.json for caps',
            measurement='90% callability in every epoch, complete panel for individual models, modern endpoint excluded'))
        publish(stage,results/'spectrum')
        print('[spectrum]',status['age'],flush=True)
