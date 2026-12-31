"""Read format.sh files and chr*.pgen from the same GRCh38 build."""
import gzip,os,subprocess,shutil,re
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import sys
sys.path.insert(1, str(Path(__file__).resolve().parents[1] / "f"))
from gwas_files import resolve_gwas
from collections import defaultdict
import numpy as np
import pandas as pd
from people import fit,holm,TARGETS,PC,genotype_test

ANCHORS={'rs1953558':('14','OR11H7'), 'rs10772420':('12','Quinine'),
         'rs4410790':('7','AHR'), 'rs2472297':('15','CYP1A1/2'),'rs9320913':('6','EA')}
TRAITS=['Cog','NonCog','G740','G741','G857','G858','G738','G855']
COLS='SNP CHR POS EA NEA BETA SE P'.split()
def files(a):
    return {t:resolve_gwas(a.edu if t in ('Cog','NonCog') else a.food, k, required=False)
            for t in TRAITS for k in [{'Cog':'eduYcog','NonCog':'eduNcog'}.get(t,t)]}

def scan(item):
    t,path=item
    with gzip.open(path,'rt') as h:sep='\t' if '\t' in h.readline() else r'\s+'
    best=[];fixed=[]
    for d in pd.read_csv(path,sep=sep,chunksize=180000,usecols=COLS,dtype={'CHR':str,'SNP':str},low_memory=False):
        p=pd.to_numeric(d.P,errors='coerce')
        d=d[p.lt(5e-8)|d.SNP.isin(ANCHORS)].copy()
        if d.empty:continue
        d.CHR=d.CHR.str.replace(r'^chr','',regex=True)
        for c in ('P','BETA','SE','POS'):d[c]=pd.to_numeric(d[c],errors='coerce')
        d=d.loc[d.CHR.isin(map(str,range(1,23))) & d.SNP.str.fullmatch('rs[0-9]+',na=False)
                &d.EA.isin(list('ACGT'))&d.NEA.isin(list('ACGT'))&d.EA.ne(d.NEA)
                &d.P.between(0,1)&d.SE.gt(0)&d.POS.gt(0)&np.isfinite(d[['SE','BETA','POS']]).all(axis=1)].copy()
        d['trait']=t
        # Resolve underflowed P values by absolute Z; normalise direction only for difference traits.
        d['abs_z']=np.abs(d.BETA/d.SE)
        d['oriented_beta']=d.BETA*(-1 if t in ('G738','G855') else 1)
        fixed+=d.loc[d.SNP.isin(ANCHORS)].to_dict('records')
        best+=d.loc[d.P.lt(5e-8)].sort_values(['P','abs_z','SNP'],ascending=[True,False,True]).head(1).to_dict('records')
    return fixed,min(best,key=lambda r:(r['P'],-r['abs_z'],r['SNP'])) if best else None

def fields(path,plink):
    if path.suffix!='.zst':
        with path.open() as s:yield from s
    else:
        with subprocess.Popen([plink,'--zst-decompress',path],stdout=subprocess.PIPE,text=True) as proc:
            yield from proc.stdout
            if proc.wait():raise RuntimeError('PVAR decompression failed')
def extract(args):
    a,ch,wanted,tmp=args
    path=a.geno/('chr'+ch);prefix=tmp/('chr'+ch)
    zst=path.with_suffix('.pvar.zst')
    pv=path.with_suffix('.pvar')
    if pv.exists() and zst.exists():raise ValueError('Ambiguous pvar for chromosome '+ch)
    if not pv.exists():pv=zst
    for f in [pv,path.with_suffix('.pgen'),path.with_suffix('.psam')]:
        if not f.is_file():raise FileNotFoundError(f)
    bypos={r['pos']:k for k,r in wanted.items() if 'pos' in r}
    candidates=defaultdict(list)
    for line in fields(pv,a.plink2):
        if line.startswith('#'):continue
        u=line.split(None,5)
        if len(u)<5:raise ValueError('Invalid pvar line')
        c,pos,name,ref,alt=u[:5]
        if name not in wanted and pos not in bypos:continue
        if c.removeprefix('chr')!=ch:raise ValueError('Chromosome mismatch')
        k=name if name in wanted else bypos[pos]
        r=wanted[k]
        if name!=k and (name.startswith('rs') or name=='.' or r.get('alleles')!=set([ref,alt])):continue
        m=re.search(r'(?:^|[;\s])(?:INFO|R2|DR2|Rsq)=([0-9.eE+-]+)',line)
        candidates[k].append((name,pos,ref,alt,float(m[1]) if m else np.nan))
    good={};report={}
    for k,r in wanted.items():
        rec={'SNP':k,'chrom':ch,'source':r['source']}
        report[k]=rec
        hits=candidates[k]
        if len(hits)!=1:
            rec['status']='absent' if not hits else 'ambiguous'
            continue
        name,pos,ref,alt,info=hits[0]
        rec.update(id_in_pgen=name,position=pos,ref=ref,alt=alt,info=info)
        if ref not in list('ACGT') or alt not in list('ACGT') or alt==ref:
            rec['status']='non_biallelic';continue
        if 'pos' in r and (pos!=r['pos'] or r['alleles']!={ref,alt}):
            rec['status']='position_or_allele_conflict';continue
        if np.isfinite(info) and info<.8:rec['status']='low_info';continue
        good[name]=k
    if not good:return report,{}
    selection=prefix.with_suffix('.ids')
    selection.write_text('\n'.join(good)+'\n')
    cmd=[a.plink2,'--pfile',path]+(['vzs'] if pv==zst else [])+[
        '--threads','1','--memory','3500','--extract',selection,'--export','A','--out',prefix]
    # Redirect private logs because the program may report participant IDs.
    with prefix.with_suffix('.stdout').open('w') as f:
        if subprocess.run(cmd,cwd=tmp,stdout=f,stderr=subprocess.STDOUT).returncode:
            raise RuntimeError('PLINK 2 export failed for chr'+ch+' (verify PGEN, PSAM and variant IDs)')
    dat=pd.read_csv(prefix.with_suffix('.raw'),sep=r'\s+',dtype={'IID':str},keep_default_na=False).set_index('IID')
    if not dat.index.is_unique or dat.index.hasnans:raise ValueError('Non-unique YGB IID')
    values={}
    for name,k in good.items():
        r=report[k]
        hit=[col for col in dat if col in (name+'_'+r['ref'],name+'_'+r['alt'])]
        if len(hit)!=1:raise ValueError('Unclear counted allele for '+k)
        v=pd.to_numeric(dat[hit[0]].replace({'NA':np.nan,'.':np.nan}),errors='raise')
        if not v.dropna().between(0,2).all():raise ValueError('Invalid dosage for '+k)
        # PLINK usually exports REF count. Every result here counts genomic ALT.
        values[k]=v if hit[0].endswith('_'+r['alt']) else 2-v
        r['status']='read'
    return report,values

def analysis(a,df,work,out,paths):
    missing=[k for k,p in paths.items() if not p.is_file()]
    if missing:raise FileNotFoundError('Missing formatted GWAS for '+','.join(missing))
    if not shutil.which(a.plink2):raise FileNotFoundError('PLINK 2 required. Set PLINK2_BIN.')
    with ThreadPoolExecutor(min(a.cores,8)) as pool:
        scans=list(pool.map(scan,paths.items()))
    leads={k:r for k,(_,r) in zip(paths,scans)}
    pd.DataFrame([r if r else {'trait':k,'SNP':'no_eligible_lead'} for k,r in leads.items()]).to_csv(out/'leads.csv',index=False)
    details=pd.DataFrame([s for fixed,_ in scans for s in fixed]+[r for r in leads.values() if r],columns=COLS+['trait','abs_z','oriented_beta']).drop_duplicates()
    todo=defaultdict(dict)
    for k in list(ANCHORS)+[r['SNP'] for r in leads.values() if r and r['SNP'] not in ANCHORS]:
        sub=details[details.SNP==k]
        tags=([ANCHORS[k][1]] if k in ANCHORS else [])+[t for t,r in leads.items() if r and r['SNP']==k]
        rec={'source':'/'.join(tags)}
        if len(sub):
            loc={(q.CHR,str(int(q.POS)),tuple(sorted([q.EA,q.NEA]))) for q in sub.itertuples()}
            if len(loc)>1:raise ValueError('Check GRCh38 coordinates and alleles of '+k)
            ch,pos,alleles=loc.pop()
            rec.update(pos=pos,alleles=set(alleles))
        else:ch=ANCHORS[k][0]
        todo[ch][k]=rec
    report={};dosages={}
    with ThreadPoolExecutor(min(a.cores,4)) as pool:
        for r,v in pool.map(extract,[(a,c,t,work) for c,t in todo.items()]):
            report.update(r);dosages.update(v)
    if not dosages:raise ValueError('No usable dosage found. Check GRCh38 variant IDs and build.')
    def align(q):
        alt=report[q.SNP].get('alt')
        return q.oriented_beta*(1 if alt==q.EA else -1) if alt in (q.EA,q.NEA) and report[q.SNP]['status']=='read' else np.nan
    details['beta_per_ALT']=[align(q) for q in details.itertuples()]
    details.to_csv(out/'GWAS_anchor_and_lead.csv',index=False)
    if a.keep:
        keep=pd.read_csv(a.keep,sep=r'\s+',dtype=str)
        if not ('IID' in keep or '#IID' in keep):raise ValueError('Expected IID header in --keep')
        sample=df.loc[df.index.isin(keep.get('IID',keep.get('#IID')))]
        rule='explicit_keep'
    elif df.ancestry.notna().any() and df.kin.notna().any():
        sample=df.loc[df.ancestry.eq(1)&df.kin.eq(0)]
        rule='22006=1_and_22021=0'
    else:
        # Never silently weaken the kinship filter.
        pd.DataFrame(report.values()).assign(analysis='need_22006_22021_or_keep').to_csv(out/'variant_qc.csv',index=False)
        return {'status':'need_22006_22021_or_keep','tests':0}
    sample=sample.dropna(subset=['sex','age','center','gen_batch',*PC]).copy()
    if len(sample)<100:raise ValueError('Fewer than 100 people after sample QC')
    rows=[];binary=[]
    for k,r in report.items():
        if k not in dosages:continue
        v=dosages.pop(k).reindex(sample.index)
        af=v.mean()/2;maf=min(af,1-af);n=v.count();mac=2*maf*n
        r.update(n=n,call_rate=n/len(v),alt_freq=af,mac=mac)
        if n==0:raise ValueError('No matching genotype IDs for '+k)
        if n<.98*len(v) or maf<.01 or mac<100:
            r['status']='low_call_or_rare';continue
        r['status']='ok';sample[k]=v
        for y in TARGETS:
            valid=sample[k].where(sample[y].notna())
            if min(valid.sum(),2*valid.count()-valid.sum())<100:continue
            rows.append(dict(alt=r['alt'],**fit(sample,y,k,snp=True)))
        if 'edu' in TARGETS:
            binary.append(dict(alt=r['alt'],**fit(sample,'degree',k,snp=True)))
        if k=='rs1953558':
            tests=pd.DataFrame([dict(SNP=k,ref=r['ref'],alt=r['alt'],**genotype_test(sample,k,y))
                                for y in ['completion','effort']])
            holm(tests).to_csv(out/'odor_genotypes.csv',index=False)
        del sample[k]
    q=pd.DataFrame(report.values());q.to_csv(out/'variant_qc.csv',index=False)
    if rows:
        # Five preselected variants and eight lead slots by ten outcomes.
        results=holm(pd.DataFrame(rows),family=(len(ANCHORS)+len(TRAITS))*len(TARGETS))
        results.to_csv(out/'variants.csv',index=False)
        if binary:
            alt=pd.concat([results[results.outcome!='edu'],pd.DataFrame(binary)],ignore_index=True)
            holm(alt,family=(len(ANCHORS)+len(TRAITS))*len(TARGETS)).to_csv(out/'variants_degree.csv',index=False)
    return dict(status='ok' if len(rows) and q.status.eq('ok').all() and len(rows)==len(report)*len(TARGETS)
        and all(r['status']=='ok' for r in rows) else 'partial',tests=len(rows),sample=rule,
        n=len(sample),missing_leads=[k for k,r in leads.items() if not r],
        odor=report['rs1953558']['status'],info_missing=int(q['info'].isna().sum()))
