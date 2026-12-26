"""A position-based study of changes in the order of two explicitly assayed ALT bases.

The globally ranked target is fixed before looking at the dated genotypes.
PCA geometry, ancient comparisons, and the external population contrasts have
distinct denominators. Never infer an ancient REF count from a split record.
"""
from pathlib import Path
from collections import Counter,defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv,os,json,hashlib,subprocess,tempfile
import pandas as pd
import numpy as np
from scipy.special import logsumexp
from scipy.spatial.distance import cdist
from scipy.stats import t
from allele_measurement import stats_technology,stats_adjust_fdr,stats_number
from integrated_modules import CHRS,publish
from research_common import atomic_json

HERE=Path(__file__).resolve().parent
OUTPUTS=['turnover_displacement','turnover_amplitude','turnover_modern','turnover_modern_blocks','turnover_flow','turnover_design','turnover_pca',
         'turnover_loci','turnover_summary','turnover_regions','turnover_exclusions','turnover_pc_balance']
MARGIN=.05
MIN_CELL=20
EPOCHS=('early','middle','recent')
SPLIT='split_ALT_records'
NATIVE='native_joint'

def save(out,name,items,why='no eligible observations'):
    x=pd.DataFrame(items)
    if x.empty:x=pd.DataFrame([dict(status='not_estimable',reason=why)])
    x.to_csv(out/(name+'.tsv'),index=False,sep='\t',na_rep='NA',float_format='%.12g')

def fingerprint(path):
    p=Path(path).resolve()
    s=p.stat()
    return [str(p),s.st_size,s.st_mtime_ns]

def positions(pvar):
    """Do not assume sorted or consecutive lifted records. Keep same-chromosome duplicates."""
    from chronology import rows
    from analysis_integrity import panel_build
    if panel_build(pvar)!='GRCh38':
        raise ValueError('Same-site turnover needs prepared GRCh38 PVAR. Check 0.split_ancient.sh output.')
    seen=defaultdict(set);dual=defaultdict(set);invalid=defaultdict(set)
    allowed=set(CHRS)
    for v in rows(pvar,('CHROM','POS','REF','ALT'),whitespace=True):
        c='chr'+v['CHROM'].removeprefix('chr');p=int(v['POS'])
        if c not in allowed or p<=0:continue
        bases=[v['REF'],*v['ALT'].split(',')]
        if len(set(bases))!=len(bases) or not set(bases)<=set('ACGT'):
            invalid[c].add(p);continue
        key=4*p+'ACGT'.index(bases[0])
        if key in seen[c] or len(bases)>2:dual[c].add(p)
        seen[c].add(key)
    # Conflicting reference identities could be suppressed during the annotation join.
    for c in dual:
        dual[c]={p for p in dual[c]-invalid[c] if sum(4*p+j in seen[c] for j in range(4))==1}
    return dual

def compare_modern(a):
    """Condition on the same site, REF and unordered pair. Marginal sign frequencies
    within each stratum give the exact expectation under random re-pairing."""
    import rank_analysis as ra
    blocks=[]
    if a.empty:return [],[]
    if (a.n<=0).any():raise ValueError('Invalid recurrence counts')
    a=a.copy();a['peer']=a.cell.str.split('_').str[0]
    for (chrom,peer,fold,cut),v in a.groupby(['chrom','peer','fold','cut']):
        totals=dict(shared=int(v.n.sum()),gnomad_flip=int(v.loc[v.gnomad!=0,'n'].sum()),
              allofus_flip=int(v.loc[v.allofus!=0,'n'].sum()),same=int(v.loc[(v.gnomad!=0)&(v.allofus==v.gnomad),'n'].sum()),
              opposite=int(v.loc[v.gnomad*v.allofus==-1,'n'].sum()))
        supported=seen=0;expected=0.
        for _,g in v.groupby('cell'):
            u=g.n.sum()
            if u<20:continue
            supported+=u
            for sign in [-1,1]:
                x=g.gnomad==sign;y=g.allofus==sign
                seen+=g.loc[x&y,'n'].sum()
                expected+=float(g.loc[x,'n'].sum())*g.loc[y,'n'].sum()/u
        blocks.append(dict(chrom=chrom,peer=peer,fold=fold,cut=cut,**totals,supported=supported,
                           matched_same=seen,expected_same=expected))
    rows=[];b=pd.DataFrame(blocks)
    for key,z in b.groupby(['peer','fold','cut']):
        q=z.drop(columns=['chrom','peer','fold','cut']).sum()
        common=dict(zip(['peer','fold','cut'],key))
        common.update({k:int(v) if k!='expected_same' else v for k,v in q.items()})
        w=z.supported>0;v=z[w];n=q.supported
        s=100*(q.matched_same-q.expected_same)
        est=s/n if n else np.nan
        jk=(s-100*(v.matched_same-v.expected_same))/(n-v.supported).replace(0,np.nan)
        err=ra.jk(est,jk)
        rows.append(dict(**common,chromosomes=len(v),excess_pp=est,**err,
             replication_pct=100*q.same/q.gnomad_flip if q.gnomad_flip else None,
             reverse_pct=100*q.same/q.allofus_flip if q.allofus_flip else None,
             direction_pct=100*q.same/(q.opposite+q.same) if q.same+q.opposite else None,
             q=None,status='estimated' if err['se'] is not None else 'descriptive_only'))
    stats_adjust_fdr(rows)
    return blocks,rows

def scan(results,stage,pvar,workers):
    """Read short prefixes in step 3 shards. Do not invalidate the Atlas cache."""
    from cross_cohort_anchor import sources
    store=Path(os.environ['ALLELE_SUMMARY_STORE'])
    gn,ao=[sources(store,name,'ALL',CHRS) for name in ('gnomad','allofus')]
    src=HERE/'turnover_stream.cpp';exe=stage/'turnover_worker'
    subprocess.run([os.getenv('CXX','g++'),'-O3','-std=c++17',str(src),'-lz','-o',str(exe)],check=True)
    code=hashlib.sha256(src.read_bytes()+(HERE/'avi_stream.cpp').read_bytes()).hexdigest()
    before=fingerprint(pvar);panel=positions(pvar)
    if before!=fingerprint(pvar):raise ValueError('PVAR changed during read')
    cache=results/'.turnover_cache';cache.mkdir(exist_ok=True)
    def work(c):
        dest=cache/c
        content=''.join(str(p)+'\n' for p in sorted(panel[c]))
        inputs=[gn[c],ao[c]]
        sig=dict(inputs=[fingerprint(f) for f in inputs],positions=hashlib.sha256(content.encode()).hexdigest(),code=code)
        files=('qc.tsv','cells.tsv','eligible.tsv')
        if os.getenv('ALLELE_REPLACE')!='TRUE' and (dest/'complete.json').is_file():
            record=json.loads((dest/'complete.json').read_text())
            if (record.get('request')==sig and all((dest/f).is_file() and
                 hashlib.sha256((dest/f).read_bytes()).hexdigest()==record['hash'].get(f) for f in files)):
                print('[turnover] reuse',c,flush=True);return dest
        with tempfile.TemporaryDirectory(dir=cache) as tmp:
            d=Path(tmp)/c;d.mkdir()
            loc=Path(tmp)/'candidate_positions';loc.write_text(content)
            subprocess.run([exe,c,*inputs,loc,d],check=True)
            if sig['inputs']!=[fingerprint(f) for f in inputs]:raise RuntimeError('Summary changed on '+c)
            atomic_json(d/'complete.json',dict(request=sig,hash={f:hashlib.sha256((d/f).read_bytes()).hexdigest() for f in files}))
            publish(d,dest)
        print('[turnover]',c,'paired summary scan complete',flush=True)
        return dest
    with ThreadPoolExecutor(max_workers=min(20,workers)) as pool:
        paths=list(pool.map(work,CHRS))
    exe.unlink()
    atomic_json(stage/'turnover_inputs.json',dict(pvar=before,shards={p.name:json.loads((p/'complete.json').read_text()) for p in paths}))
    cells=[pd.read_table(p/'cells.tsv') for p in paths]
    blocks,z=compare_modern(pd.concat([x for x in cells if len(x)],ignore_index=True) if any(map(len,cells)) else pd.DataFrame())
    save(stage,'turnover_modern',z);save(stage,'turnover_modern_blocks',blocks)
    flow=pd.concat([pd.read_table(p/'qc.tsv') for p in paths]).to_dict('records')
    return paths,flow

def targets(paths):
    for p in paths:
        with (p/'eligible.tsv').open() as f:
            for s in csv.DictReader(f,delimiter='\t'):
                ch=s['chrom'].removeprefix('chr');pos=int(s['pos'])
                b1,b2=s['b1'],s['b2']
                cnt={s['b'+j]:(int(s['ac'+j]),int(s['an'+j])) for j in '12'}
                yield dict(chrom=ch,pos=pos,ref=s['ref'],site_id=f"{ch}:{pos}:{s['ref']}",alts=b1+','+b2,
                    primary_alt=b1,secondary_alt=b2,_counts=cnt,locus_n_alt_ac5=2,
                    partition=s['shared'],family='turnover',group='case',extra=s)

def plans(mapped,index,flow):
    import chronology as ct
    out=[];qc=Counter()
    for start in range(0,len(mapped),20000):
        g=mapped[start:start+20000]
        _,notes=ct.allele_catalog_contrasts(g,index)
        bysite=defaultdict(dict)
        for r in notes:
            if r['role']!='REF':bysite[r['site_id']][r['role']]=r
        for row in g:
            pair=bysite[row['site_id']];a,b=pair['primary'],pair['secondary']
            c='chr'+row['chrom']
            if 'measurement_plan' not in a or 'measurement_plan' not in b:
                qc[c,'excluded_'+a['panel_status']+'_'+b['panel_status']]+=1;continue
            if a['pvar_index']==b['pvar_index'] and a['allele_idx']==b['allele_idx']:
                raise ValueError('Two distinct bases mapped to one encoded allele')
            form=NATIVE if a['counting_scope']==b['counting_scope']=='native_joint_nucleotide_count' else SPLIT
            qc[c,'two_HQ_bases_'+form]+=1
            s=row['extra']
            info={k:s[k] for k in ['NFE_gap','EUR_gap','AFR_g_gap','AFR_a_gap']}
            info.update(chrom=c,pos=row['pos'],ref=row['ref'],ALT1=a['allele'],ALT2=b['allele'],
                        AF1=a['modern_af'],AF2=b['modern_af'],shared=int(s['shared']),local_order=int(s['local_order']),coding=form)
            out.append((info,a,b))
    flow.extend(dict(chrom=c,metric=k,n=n) for (c,k),n in sorted(qc.items()))
    return sorted(out,key=lambda x:min(x[1]['pvar_index'],x[2]['pvar_index']))

def draw_pgen(prefix,n,items):
    from allele_measurement import read_counted_dosage,open_pgen_with_pvar,panel_pvar
    if not items:return
    with open_pgen_with_pvar(str(prefix)+'.pgen',panel_pvar(prefix),n) as r:
        for meta,a,b in items:
            yield meta,read_counted_dosage(r,a['measurement_plan'],n),read_counted_dosage(r,b['measurement_plan'],n)

def geometry(x,modern=None):
    """Mean pairwise squared distance = twice the trace of the sample covariance."""
    if len(x)<2:return {}
    cen=x.mean(0);z=x-cen
    v=np.sum(z*z)/(len(x)-1)
    out=dict(n=len(x),pc1=cen[0],pc2=cen[1],rms_between=np.sqrt(2*v))
    if modern is not None and len(modern)>=2:
        m=modern.mean(0);dis=np.linalg.norm(x-m,axis=1)
        out.update(centroid_distance=np.linalg.norm(cen-m),median_person_distance=np.median(dis),
                   corrected_squared_distance=np.sum((cen-m)**2)-v/len(x)-np.var(modern,axis=0,ddof=1).sum()/len(modern))
    return out

def period(age):
    if 5000<=age<8000:return 'early'
    if 2000<=age<5000:return 'middle'
    if 0<=age<2000:return 'recent'
    return 'oldest'

def common_cells(records,windows,field):
    cells=defaultdict(lambda:defaultdict(list))
    for i,r in records.items():
        if r['period'] not in windows:continue
        group=tuple(r[k] for k in field)
        if any(k.lower() in ('','unknown','nan','na','.') for k in group):continue
        cells[group][r['period']].append(i)
    return {k:{w:np.array(z[w],int) for w in windows} for k,z in sorted(cells.items()) if min(len(z[w]) for w in windows)>=MIN_CELL}

def groups_weights(cells):
    sizes={k:min(map(len,g.values())) for k,g in cells.items()}
    return {k:v/sum(sizes.values()) for k,v in sizes.items()}

def mean_vec(values,cells,weights,w):
    return sum(weights[k]*values[cells[k][w]].mean(axis=0) for k in weights)

def match_pcs(z,cells):
    # First find within-region/technology nearest candidates using PC1–10.
    # Greedy allocation without replacement, prioritizing the scarcest matches.
    pairs={};dist=[]
    for k,g in cells.items():
        a,b=g['early'],g['recent']
        d=cdist(z[a],z[b])/np.sqrt(z.shape[1])
        allowed=d<=.5
        valid=allowed.sum(1)
        order=np.lexsort((np.arange(len(a)),d.min(1),valid))
        used=np.zeros(len(b),bool);j=[];l=[];ds=[]
        for ix in order:
            if not valid[ix]:continue
            choices=np.where(allowed[ix]&~used)[0]
            if not len(choices):continue
            t=choices[np.argmin(d[ix,choices])]
            used[t]=True;j.append(a[ix]);l.append(b[t]);ds.append(d[ix,t])
        if len(j)>=MIN_CELL:
            pairs[k]={'early':np.array(j),'recent':np.array(l)}
            dist.extend(ds)
    return pairs,dist

def displacement(pc,windows,label,reg):
    """Exact two-component identity on the common set of strata.
    Changes in cell shares plus changes in cell means reconstruct observed displacement.
    """
    frames={k:{w:ids[np.isfinite(pc[ids,:2]).all(axis=1)] for w,ids in v.items()} for k,v in reg.items()}
    frames={k:g for k,g in frames.items() if min(map(len,g.values()))>=MIN_CELL}
    if not frames:return None
    totals=[];props=[];centres=[];spreads=[]
    for w in windows:
        sets=[pc[g[w],:2] for g in frames.values()]
        n=np.array([len(x) for x in sets])
        totals.append(int(n.sum()));props.append(n/n.sum())
        centres.append(np.array([x.mean(0) for x in sets]))
        spreads.append(np.array([np.var(x,axis=0,ddof=1).sum() for x in sets]))
    p,q=props;a,b=centres
    observed=q@b-p@a
    within=((q+p)/2)@(b-a)
    mix=(q-p)@((a+b)/2)
    if not np.allclose(observed,within+mix,rtol=0,atol=1e-10):raise ArithmeticError('PC shift does not reconcile')
    row=dict(contrast=label,earlier_n=totals[0],later_n=totals[1],strata=len(frames),
             regions=len({k[0] for k in frames}),status='descriptive_only')
    for k,r in [('observed',observed),('within',within),('composition',mix)]:
        row.update({k+'_PC1':r[0],k+'_PC2':r[1],k+'_norm':np.linalg.norm(r)})
    for j,t in enumerate(['earlier','later']):
        row[t+'_within_rms']=np.sqrt(2*((p+q)/2)@spreads[j])
    return row

def design(people,coords,out):
    n=len(people);meta={}
    modern=np.array([i for i,s in enumerate(people) if s.get('cohort')=='modern' and s.get('include')=='1'],int)
    available=[i for i,s in enumerate(people) if s.get('age_scope')=='primary_ancient' and s['formal']
               and 0<=s['age_bp']<=10000]
    def read_pc(i):
        return np.asarray(coords.get(people[i]['sample_id'],[]),float).ravel()
    def good(i,npc):return len(read_pc(i))>=npc and np.isfinite(read_pc(i)[:npc]).all()
    m=np.array([read_pc(i)[:2] for i in modern if good(i,2)]).reshape(-1,2)
    dated=[i for i in available if good(i,2)]
    pc=np.full((n,10),np.nan)
    for i in dated:
        a=read_pc(i);pc[i,:min(len(a),10)]=a[:10]
    rows=[]
    for label,li in [('all',dated),*[(reg,[i for i in dated if people[i]['region']==reg]) for reg in sorted({people[i]['region'] for i in dated})]]:
        for k in range(10):
            ids=[i for i in li if min(9,int(people[i]['age_bp']//1000))==k]
            if len(ids)<MIN_CELL:continue
            rows.append(dict(region=label,period='bin_'+str(k),**geometry(pc[ids,:2],m)))
        for w in (*EPOCHS,'oldest'):
            ids=[i for i in li if period(people[i]['age_bp'])==w]
            if len(ids)>=MIN_CELL:rows.append(dict(region=label,period=w,**geometry(pc[ids,:2],m)))
    if len(m)>=MIN_CELL:rows.append(dict(region='all',period='modern_reference',**geometry(m)))
    save(out,'turnover_pca',rows)
    for i in available:
        s=people[i]
        meta[i]=dict(period=period(s['age_bp']),region=s['region'],tech=stats_technology(s),source=str(s.get('data_source','unknown')))
    core=common_cells(meta,EPOCHS,['region','tech'])
    middle={i:dict(v,period='before' if people[i]['age_bp']>=5000 else 'after')
            for i,v in meta.items() if 4000<=people[i]['age_bp']<6000}
    mid=common_cells(middle,['before','after'],['region','tech'])
    moves=[displacement(pc,('early','recent'),'early_to_recent',core),
           displacement(pc,('before','after'),'5ka_exploratory',mid)]
    save(out,'turnover_displacement',[z for z in moves if z is not None],'no common regional and technical support')
    raw={w:np.array([i for i in available if meta[i]['period']==w],int) for w in (*EPOCHS,'oldest')}
    design_rows=[];balance=[];weights=groups_weights(core)
    sets={'primary':core,'region':common_cells(meta,EPOCHS,['region']),
          'source':common_cells(meta,EPOCHS,['region','tech','source'])}
    # The coverage column is interpreted on the scale of the original released metadata.
    high={i:r for i,r in meta.items() if (stats_number(people[i].get('target_coverage')) or 0)>=1}
    sg={i:r for i,r in meta.items() if r['tech']=='shotgun_label'}
    sets['coverage_ge1']=common_cells(high,EPOCHS,['region','tech'])
    sets['shotgun']=common_cells(sg,EPOCHS,['region'])
    for name,d in [*sets.items(),("5ka_exploratory",mid)]:
        if not d:design_rows.append(dict(design=name,group='unsupported',n=0))
        for k,g in d.items():
            design_rows.append(dict(design=name,group='|'.join(k),weight=groups_weights(d)[k],
                                **{w:len(ids) for w,ids in g.items()}))
    for w,v in raw.items():
        design_rows.append(dict(design='metadata',group=w,n=len(v)))
    design_rows.append(dict(design='metadata',group='modern',n=len(modern)))
    pcset={i:r for i,r in meta.items() if np.isfinite(pc[i]).all() and r['period']!='oldest'}
    pcbase=common_cells(pcset,EPOCHS,['region','tech'])
    pairs={};ok=False
    if pcbase:
        scale=pc[list(pcset)].std(0,ddof=1)
        if np.all(scale>1e-10):
            z=pc/scale
            pairs,dist=match_pcs(z,pcbase)
            if pairs:
                wp=groups_weights(pairs)
                for k,p in pairs.items():
                    design_rows.append(dict(design='PC10',group='|'.join(k),early=len(p['early']),recent=len(p['recent']),weight=wp[k]))
                for label,frame in [('same_strata_before',pcbase),('matched',pairs)]:
                    b=mean_vec(z,frame,wp,'early')-mean_vec(z,frame,wp,'recent')
                    for j,v in enumerate(b):balance.append(dict(design=label,PC=j+1,standardized_difference=v))
                ok=len(dist)>=100 and len({k[0] for k in pairs})>=2 and max(abs(b))<=.1
                design_rows.append(dict(design='PC10',group='summary',n=len(dist),median_rms_pc_dist=np.median(dist),max_abs_SMD=max(abs(b)),balanced=int(ok)))
    # Compare the same temporal samples before and after geography/technology standardization.
    for label,d in [('raw',{'pooled':{w:raw[w] for w in EPOCHS}}),*sets.items()]:
        d2={k:{w:ids[np.isfinite(pc[ids,:2]).all(axis=1)] for w,ids in g.items()} for k,g in d.items()}
        d2={k:g for k,g in d2.items() if min(map(len,g.values()))>=MIN_CELL}
        if d2:
            wd=groups_weights(d2)
            for w in EPOCHS:
                v=mean_vec(pc[:,:2],d2,wd,w)
                design_rows.append(dict(design=label,group='PC_centroid_'+w,pc1=v[0],pc2=v[1],distance_to_modern=np.linalg.norm(v-m.mean(0)) if len(m)>=MIN_CELL else None))
    save(out,'turnover_design',design_rows);save(out,'turnover_pc_balance',balance,'no common support on 10 PCs')
    return dict(raw=raw,mid=mid,cells=core,weights=weights,sets=sets,modern=modern,pcbase=pcbase,pairs=pairs,balanced=ok)

def weighted(gaps,cells,weights,w):
    """Descriptive pointwise intervals. Gaps use per-person allele count differences / 2."""
    means=[];variances=[];den=[];eff=0.
    for k,v in weights.items():
        a=gaps[:,cells[k][w]]
        means.append(v*a.mean(1));variances.append(v*v*a.var(1,ddof=1)/a.shape[1])
        den.append(a.shape[1]-1);eff+=v*v/a.shape[1]
    beta=np.sum(means,0);var=np.sum(variances,0)
    dof=np.sum(np.array(variances)**2/np.asarray(den)[:,None],0)
    df=np.divide(var*var,dof,out=np.full(len(beta),np.nan),where=dof>0)
    half=np.sqrt(var)*t.ppf(.975,df)
    return beta,half,1/eff,var

def evidence(gaps,cells,weights,w,sign):
    """Conservative one-sided bound for a weighted mean above +0.05.

    Under independent people with fixed weights a_i, E product_i(1 + lambda
    * a_i/max(a) * (sign*D_i - margin)) <= exp(lambda/max(a) * (sum(a_i
    * E[sign*D_i])-margin)) <= 1 under H0. Factors are non-negative.
    Average e-values over a fixed grid, then invert by Markov's inequality.
    Counts are reduced to the five possible diploid differences to bound RAM.
    """
    grid=np.array([.02,.05,.1,.2,.35,.5,.7,.9])
    z=np.zeros((len(gaps),len(grid)))
    largest=max(v/len(cells[k][w]) for k,v in weights.items())
    vals=np.arange(-2,3)/2
    for k,v in weights.items():
        x=gaps[:,cells[k][w]]
        hist=np.column_stack([(x==t).sum(1) for t in vals])
        if not (hist.sum(1)==x.shape[1]).all():raise ValueError('Invalid or missing diploid difference')
        factor=(v/x.shape[1])/largest
        z+=hist@np.log1p((sign*vals[:,None]-MARGIN)*grid[None,:]*factor)
    return np.exp(np.clip(np.log(len(grid))-logsumexp(z,axis=1),-700,0))

def holm(p,n_total):
    p=np.asarray(p,float)
    if n_total<len(p) or not np.isfinite(p).all() or np.any((p<0)|(p>1)):raise ValueError('Invalid multiplicity family')
    ix=np.argsort(p);y=np.ones(len(p))
    y[ix]=np.minimum(1,np.maximum.accumulate((n_total-np.arange(len(p)))*p[ix]))
    return y

def estimates(vals,info,d):
    """Block of sites by people. All primary ancient genotypes must be called."""
    x=np.stack(vals).astype(float)*.5
    a,b=x[:,0,:],x[:,1,:]
    gap=b-a;v=pd.DataFrame(info)
    for w,ix in d['raw'].items():
        if len(ix)<MIN_CELL:continue
        v[w+'_unadjusted_pp']=100*gap[:,ix].mean(1)
    m=d['modern']
    v['modern_n']=0;v['modern_gap_pp']=np.nan
    if len(m)>=MIN_CELL:
        va=a[:,m];vb=b[:,m];valid=(va>=0)&(vb>=0)
        total=valid.sum(1)
        good=(total>=max(MIN_CELL,.95*len(m)))&~np.any(valid&(va+vb>1),axis=1)
        v['modern_n']=total
        v.loc[good,'modern_gap_pp']=100*np.where(valid,vb-va,0).sum(1)[good]/total[good]
    g=d['cells'];weights=d['weights']
    error={}
    for w in EPOCHS:
        value,half,eff,error[w]=weighted(gap,g,weights,w)
        v[w+'_ALT1_pct']=100*mean_vec(a.T,g,weights,w)
        v[w+'_ALT2_pct']=100*mean_vec(b.T,g,weights,w)
        v[w+'_gap_pp']=100*value
        if not np.allclose(v[w+'_ALT2_pct']-v[w+'_ALT1_pct'],100*value):raise ArithmeticError('Component mismatch')
        v[w+'_low_pp']=100*(value-half);v[w+'_high_pp']=100*(value+half)
        v[w+'_effective_n']=eff
    v['swing_pp']=v.early_gap_pp-v.recent_gap_pp
    v['swing_noise_pp2']=10000*(error['early']+error['recent'])
    if d['mid']:
        mz=d['mid'];mw=groups_weights(mz)
        before,_,_,vb=weighted(gap,mz,mw,'before')
        after,_,_,va=weighted(gap,mz,mw,'after')
        v['before_5ka_pp']=100*before;v['after_5ka_pp']=100*after
        v['step_5ka_pp']=100*(before-after)
        v['step_5ka_noise_pp2']=10000*(vb+va)
    v['early_p_bound']=evidence(gap,g,weights,'early',1)
    v['recent_p_bound']=evidence(gap,g,weights,'recent',-1)
    v['intersection_p']=np.maximum(v.early_p_bound,v.recent_p_bound)
    v['swing_raw_pp']=v.early_unadjusted_pp-v.recent_unadjusted_pp
    for label in ('source','region','coverage_ge1','shotgun'):
        z=d['sets'][label]
        if z:
            for w in ('early','recent'):
                v[label+'_'+w+'_pp']=100*mean_vec(gap.T,z,groups_weights(z),w)
    if d['pairs']:
        wp=groups_weights(d['pairs'])
        for name,groups in [('supported',d['pcbase']),('PC10',d['pairs'])]:
            for w in ('early','recent'):
                v[name+'_'+w+'_pp']=100*mean_vec(gap.T,groups,wp,w)
            v[name+'_swing_pp']=v[name+'_early_pp']-v[name+'_recent_pp']
        v['PC10_balance_ok']=int(d['balanced'])
    rows=[];stable=[]
    for reg in sorted({k[0] for k in g}):
        z={k:y for k,y in g.items() if k[0]==reg};other={k:y for k,y in g.items() if k[0]!=reg}
        r=v[['chrom','pos','ref','ALT1','ALT2']].copy();r['region']=reg
        for w in EPOCHS:
            r[w+'_gap_pp']=100*mean_vec(gap.T,z,groups_weights(z),w)
            if other:r['omit_'+w+'_pp']=100*mean_vec(gap.T,other,groups_weights(other),w)
        if other:stable.append((r.omit_early_pp>0)&(r.omit_recent_pp<0))
        rows.append(r)
    v['leave_region_out_consistent']=np.all(stable,axis=0).astype(int) if stable else np.nan
    return v,pd.concat(rows,ignore_index=True)

def amplitude(z):
    """Unselected, noise-corrected mean square. Retain negative values.
    Jackknife intervals reflect chromosome variation only.
    """
    import rank_analysis as ra
    rows=[]
    for label,h in [('primary',z[z.local_order==1]),('all_HQ_K2',z),('primary_native_only',z[(z.coding==NATIVE)&(z.local_order==1)])]:
        if not len(h):continue
        for key in ('swing','step_5ka'):
            if key+'_pp' not in h:continue
            gap=h[key+'_pp'];noise=h[key+'_noise_pp2']
            sq=gap**2-noise
            by=sq.groupby(h.chrom).agg(['sum','size'])
            est=float(sq.mean())
            dels=(sq.sum()-by['sum'])/(len(h)-by['size']).replace(0,np.nan)
            err=ra.jk(est,dels)
            rows.append(dict(panel=label,contrast=key,positions=len(h),chromosomes=len(by),mean_pp=gap.mean(),
                     raw_ms_pp2=(gap**2).mean(),sampling_variance_pp2=noise.mean(),corrected_ms_pp2=est,
                     rms_pp=np.sqrt(est) if est>0 else None,chr_low_pp2=err['ci_low'],chr_high_pp2=err['ci_high'],
                     status='descriptive_only'))
    return rows

def analyse(out,people,coords,items,stream,flow):
    """One family chosen without looking at dates or genotype trajectories.
    Rows failing subsequent genotype checks remain in the Holm denominator.
    """
    d=design(people,coords,out)
    for c,sub in pd.DataFrame(flow,columns=['chrom','metric','n']).groupby('chrom'):
        if sub.metric.duplicated().any():raise ValueError('Duplicate flow statistic on '+c)
    primary=sum(int(m['local_order']) for m,_,_ in items)
    flow.extend([dict(chrom='all',metric='HQ_pair_total',n=len(items)),
                 dict(chrom='all',metric='primary_family_before_genotype_QC',n=primary)])
    cells=d['cells']
    failure=None
    if not cells:failure='no supported region by technology strata'
    elif not items:failure='no dual HQ site'
    if failure:
        save(out,'turnover_flow',flow)
        for k in ['turnover_amplitude','turnover_loci','turnover_summary','turnover_regions','turnover_exclusions']:save(out,k,[],failure)
        return
    allids=np.concatenate([v for v in d['raw'].values() if len(v)])
    exclusion=[];keep=[];arrays=[];results=[];regions=[];total=0
    def emit():
        if not keep:return
        v,z=estimates(arrays,keep,d)
        results.append(v);regions.append(z);arrays.clear();keep.clear()
    for meta,u,v in stream:
        total+=1
        x=u[allids];y=v[allids]
        missing=int(np.sum((x<0)|(y<0)))
        impossible=int(np.sum(x+y>2))
        if missing or impossible:
            exclusion.append(dict(chrom=meta['chrom'],pos=meta['pos'],ref=meta['ref'],coding=meta['coding'],
                                local_order=meta['local_order'],missing=missing,incompatible=impossible))
            continue
        keep.append(meta);arrays.append(np.stack([u,v]))
        if len(keep)==128:emit()
    emit()
    if total!=len(items):raise ValueError('PGEN rows do not reconcile with two-base plans')
    retained=sum(map(len,results))
    if retained+len(exclusion)!=len(items):raise ValueError('Invalid turnover denominator')
    flow.extend([dict(chrom='all',metric='retained_after_QC',n=retained),
                 dict(chrom='all',metric='any_impossible_ancient_sum',n=sum(s['incompatible']>0 for s in exclusion)),
                 dict(chrom='all',metric='any_missing_ancient_call',n=sum(s['missing']>0 for s in exclusion))])
    save(out,'turnover_flow',flow)
    if not exclusion:exclusion=[dict(status='complete',reason='no exclusions',n=0)]
    save(out,'turnover_exclusions',exclusion)
    if not retained:
        for k in ('turnover_amplitude','turnover_loci','turnover_regions','turnover_summary'):save(out,k,[],'no position passed genotype QC')
        return
    z=pd.concat(results,ignore_index=True)
    if z.duplicated(['chrom','pos']).any():raise ValueError('Repeated position in turnover study')
    ix=z.local_order.eq(1);z['holm_p']=np.nan
    if ix.any():z.loc[ix,'holm_p']=holm(z.loc[ix,'intersection_p'],primary)
    z['large_switch']=(z.early_gap_pp>5)&(z.recent_gap_pp< -5)
    z['corrected_switch']=z.large_switch&z.holm_p.le(.05)
    z['modern_confirms_sign']=np.where(z.modern_gap_pp.notna(),(z.modern_gap_pp<0).astype(int),np.nan)
    z['strict_follow_up']=z.corrected_switch&z.modern_confirms_sign.eq(1)&z.leave_region_out_consistent.eq(1)
    for tag in ('region','source','coverage_ge1','shotgun','PC10'):
        if tag+'_early_pp' in z:
            z[tag+'_switch_sign']=(z[tag+'_early_pp']>0)&(z[tag+'_recent_pp']<0)
    z['representation']=np.where(z.coding.eq(NATIVE),'native','separate_marginal_counts_only')
    z=z.sort_values(['holm_p','swing_pp'],ascending=[True,False],na_position='last')
    save(out,'turnover_amplitude',amplitude(z))
    save(out,'turnover_loci',z);save(out,'turnover_regions',pd.concat(regions,ignore_index=True))
    report=[]
    for name,v in [('primary',z[ix.reindex(z.index)]),('same_order_global',z[z.shared==1]),('all_HQ_K2',z),
                   ('primary_native_only',z[(z.local_order==1)&(z.coding==NATIVE)])]:
        if not len(v):
            report.append(dict(panel=name,eligible=0,status='not_estimable',reason='no supported sites'));continue
        confirmed=name.startswith('primary')
        for b in (0,2,5,10):
            flip=(v.early_gap_pp>b)&(v.recent_gap_pp< -b)
            hit=v[flip]
            nr=len(hit)
            report.append(dict(panel=name,eligible=len(v),margin_pp=b,n_switch=nr,
                pct_switch=100*nr/len(v),n_chromosomes=hit.chrom.nunique(),modern_testable=int(hit.modern_gap_pp.notna().sum()),
                modern_same_sign=int((hit.modern_gap_pp<0).sum()),region_consistent=int(hit.leave_region_out_consistent.eq(1).sum()),
                n_holm=int(v.corrected_switch.sum()) if confirmed and b==5 else None,
                n_follow_up=int(v.strict_follow_up.sum()) if confirmed and b==5 else None,
                n_holm_family=primary if confirmed and b==5 else None,
                median_swing_pp=hit.swing_pp.median() if nr else None,
                status='estimated' if confirmed and b==5 else 'descriptive_only'))
    save(out,'turnover_summary',report)

def document(data,out):
    if 'turnover_flow' not in data:return
    lines=['# Order of the same alternative bases through time','',
        'The primary test fixes the catalogue ranking before reading the ancient genotypes. Both alternatives must be called in both the NFE and EUR groups and the same leading base must be present in the full gnomAD and All of Us summaries. The NFE and EUR labels do not define identical populations.','',
        'At each position D is the frequency of modern ALT2 minus that of modern ALT1. The endpoints are 5,000–8,000 and 0–2,000 years before present. The middle window spans 2,000–5,000 years. Endpoints have the same regional and measurement technology weights. Positive D means that modern ALT2 led among those two bases.','']
    z=data.get('turnover_summary',pd.DataFrame())
    r=z[(z.panel=='primary')&(z.margin_pp==5)] if 'margin_pp' in z else pd.DataFrame()
    if len(r) and r.iloc[0].eligible>0:
        a=r.iloc[0]
        lines+= [f'Among {int(a.eligible):,} eligible positions, {int(a.n_switch):,} had D above +5 percentage points early and below −5 points recently. {int(a.n_holm):,} passed the two-endpoint Holm test across {int(a.n_holm_family):,} targets. {int(a.n_follow_up):,} also had the expected sign in the separate modern panel and retained direction in every regional deletion.','']
    else:lines+=['The primary comparison could not be estimated. See turnover_flow.tsv and turnover_design.tsv.','']
    lines+=['The 5-point margin is an analysis choice. Other margins and results outside the primary panel are descriptive. An eligible position does not need to satisfy the middle-window sign or the modern-panel sign. The panel of modern individuals is a separate diagnostic.','',
        'Check turnover_pc_balance.tsv before comparing supported_swing_pp and PC10_swing_pp. A difference after PC matching cannot establish selection or the source of introgressed DNA. Imputation, dates, migration, site clustering and residual population structure remain potential explanations. Split counts do not establish native multiallelic genotypes. The per-person probability bound assumes independent individuals.','',
        'For modern transfer, start with peer AFR, cut 0.001, fold 2. Replication means a matching reversal at the same coordinate and for the same two nucleotides in NFE versus AFR and EUR versus AFR. The random re-pairing expectation preserves the observed reversal directions within chromosome, reference, unordered ALT pair and frequency class. The intervals use chromosome deletion.']
    lines+=['','## Modern population comparisons','']
    Q=data.get('turnover_modern',pd.DataFrame())
    if 'fold' in Q:
        for _,v in Q[(Q.fold==2)&(Q.cut==.001)].iterrows():
            lines+=[f"- {v.peer} comparison. Of {int(v.shared):,} jointly supported pairs, gnomAD showed {int(v.gnomad_flip):,} reversals. All of Us reproduced the direction at {int(v.same):,} and reversed the opposite way at {int(v.opposite):,}. The remaining comparisons did not meet the twofold criterion in All of Us."]
    else:lines+=['Insufficient jointly measured population records.']
    lines+=['','## Figure S10','',
        'Panel a compares the distance of the sample centroid and the median individual distance to the modern centroid. Panel b requires a twofold difference in both groups, with NFE or EUR versus AFR. Denominators are shared, testable gnomAD reversals. Panel c shades early D above +5 and recent D below −5 percentage points. Red points pass Holm correction. Panel d adds the modern and leave-region-out sign checks. No strong reversal is asserted from point estimates alone.',
        'Read the source-stratified, shotgun and coverage ≥1 sensitivity columns beside the regional contrasts when present. A missing comparison means inadequate common support. All these sensitivities use the original panel genotype calls.']
    lines+=['','## Geometry and amplitude','',
        'turnover_displacement.tsv separates centroid changes within shared strata from shifts in the frequency of those strata. PC1 and PC2 components add. Distances do not. The early and recent comparison uses shared support across all three periods. The 5,000-year transition was chosen after inspecting the plot and is exploratory.',
        'turnover_amplitude.tsv averages squared changes of ALT2 minus ALT1 over all supported sites before subtracting individual sampling variance. Negative estimates are retained. The main swing is early minus recent. The exploratory 5 ka step compares 5–6 with 4–5 millennia before present.',
        'All locus gaps and changes with suffix pp are in percentage points. The four modern NFE_gap, EUR_gap, AFR_g_gap and AFR_a_gap columns are fractions. The position is GRCh38. The comparison concerns the two recorded alternatives only.']
    (out/'Turnover.md').write_text('\n'.join(lines)+'\n')

def figure(data,out):
    """Replace the old regional sensitivity plot. Its numeric estimates stay in Table S10."""
    from spectrum_figures import grid,title
    from spectrum_figures import snapshot, navy, teal, pink, light
    f,axes=grid(4,h=6.65)
    def unavailable(ax,reason):
        ax.set(xticks=[],yticks=[]);ax.spines[:].set_visible(False)
        ax.text(.5,.5,reason,transform=ax.transAxes,ha='center',va='center',fontsize=9,color=navy)
    a,b,c,d=axes
    title(a,'a   Distance in PC1–PC2 space')
    p=data.get('turnover_pca',pd.DataFrame())
    if {'region','period','median_person_distance'}<=set(p):
        p=p[(p.region=='all')&p.period.str.startswith('bin_')].copy()
        p['ka']=p.period.str.slice(4).astype(int)+.5
        p=p.set_index('ka').reindex(np.arange(.5,10,1))
        for i,name,col in [('centroid_distance','Group centre',pink),('median_person_distance','Median person',teal)]:
            a.plot(p.index,p[i],'-o',label=name,color=col,lw=1.4,ms=3.6)
        a.set(xlim=(10,0),ylim=(0,None),xlabel='Millennia before present',ylabel='Distance to modern centre')
        a.legend(fontsize=7.5,frameon=False,loc='best')
    else:unavailable(a,'No modern reference')
    title(b,'b   Same reversal in All of Us')
    q=data.get('turnover_modern',pd.DataFrame())
    if 'peer' in q:q=q[(q.fold==2)&(q.gnomad_flip>0)&(q.peer=='AFR')].sort_values('cut')
    else:q=pd.DataFrame()
    if len(q):
        label=[f'{100*x:g}%' for x in q.cut];y=np.arange(len(q))[::-1]
        b.barh(y,q.replication_pct,height=.48,color=teal)
        for j,(_,r) in enumerate(q.iterrows()):
            val=r.replication_pct
            b.text(val-2 if val>55 else val+2,y[j],f'{int(r.same):,} / {int(r.gnomad_flip):,}',va='center',
                   ha='right' if val>55 else 'left',color='white' if val>55 else navy,fontsize=7.8)
        b.set(yticks=y,yticklabels=label,xlim=(0,100),xlabel='Reproduced direction (%)',ylabel='Minimum AF in all groups')
    else:unavailable(b,'No eligible AFR comparisons')
    title(c,'c   Early and recent rank differences')
    z=data.get('turnover_loci',pd.DataFrame())
    if 'local_order' in z:z=z[z.local_order==1]
    else:z=pd.DataFrame()
    if len(z):
        extent=max(10,np.max(abs(z[['early_gap_pp','recent_gap_pp']].to_numpy()))*1.08)
        c.fill_between([5,extent],-extent,-5,color='#FBE8ED')
        c.plot([-extent,extent],[-extent,extent],ls='--',lw=.65,color='#97AAB3')
        c.axvline(0,color=light,lw=.6);c.axhline(0,color=light,lw=.6)
        c.scatter(z.early_gap_pp,z.recent_gap_pp,s=7,alpha=.42,color=navy,lw=0,rasterized=True)
        hit=z[z.holm_p.le(.05)]
        if len(hit):c.scatter(hit.early_gap_pp,hit.recent_gap_pp,s=25,c=pink,edgecolor='white',lw=.4)
        c.set(xlim=(-extent,extent),ylim=(-extent,extent),xlabel='Early ALT2 − ALT1 (pp)',ylabel='Recent ALT2 − ALT1 (pp)')
    else:unavailable(c,'No primary sites')
    title(d,'d   Evidence for rank reversal')
    q=data.get('turnover_summary',pd.DataFrame())
    if 'margin_pp' in q:q=q[(q.panel=='primary')&(q.margin_pp==5)]
    else:q=pd.DataFrame()
    if len(q):
        r=q.iloc[0];vals=[r.n_switch,r.n_holm,r.n_follow_up]
        d.barh([2,1,0],vals,height=.51,color=[teal,pink,navy])
        mx=max(1,max(vals));d.set_xlim(0,1.29*mx)
        for i,v in enumerate(vals):d.text(v+.03*mx,2-i,f'{int(v):,}',va='center',size=8.5)
        d.set(yticks=[2,1,0],yticklabels=['5 pp each','Holm','Follow-up'],xlabel=f'Positions among {int(r.eligible):,} eligible sites')
        from matplotlib.ticker import MaxNLocator
        d.xaxis.set_major_locator(MaxNLocator(integer=True,nbins=4))
    else:unavailable(d,'No primary sites')
    snapshot(f,out,'FigS10')
