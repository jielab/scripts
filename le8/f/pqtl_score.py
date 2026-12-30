"""Offline, allele-aware PLINK2 scoring of external protein weights on YGB GRCh38."""
from pathlib import Path
import gzip, os, subprocess, re, sys
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"0f"))
from pgs_match_ids import open_pvar

def textfile(f):
    return (gzip.open if f.suffix in ('.gz','.bgz') else open)(f,'rt',encoding='utf-8-sig')

def weights(path):
    """Standard table or OmicsPred PGS Catalog harmonised to GRCh38."""
    with textfile(path) as f:
        meta={}
        for l in f:
            if not l.startswith('#') or l.startswith('#CHROM'): break
            if '=' in l:
                k,v=l.strip().lstrip('#').split('=',1)
                meta[k.lower()]=v
        h=l.strip().lstrip('#').lower().split()
        ix={s:i for i,s in enumerate(h)}
        def idx(*opts):
            for x in opts:
                if x in ix:return ix[x]
            raise ValueError(f'{path}: missing {opts}')
        hm='hm_pos' in ix
        build=meta.get('hmpos_build' if hm else 'genome_build','38')
        if build.lower() not in ('grch38','38','hg38'):raise ValueError('Require GRCh38: '+str(path))
        chrom,pos=(idx('hm_chr'),idx('hm_pos')) if hm else (idx('chr','chrom','chr_name'),idx('bp38','bp','pos','chr_position'))
        ea,oa,beta=idx('effect_allele','ea','a1'),idx('other_allele','nea','a2','hm_inferotherallele'),idx('effect_weight','beta','b')
        rs=ix.get('rsid',ix.get('snp'))
        for l in f:
            if not l.strip():continue
            r=l.rstrip('\r\n').split('\t') if '\t' in l else l.split()
            if len(r)!=len(h):raise ValueError('Malformed weight row in '+str(path))
            if 'build' in ix and r[ix['build']].lower() not in ('38','grch38','hg38'): raise ValueError('Non-GRCh38 row')
            c=r[chrom].lower().removeprefix('chr')
            if not c.isdigit() or not 1<=int(c)<=22 or not r[pos].isdigit():continue
            u,v=r[ea].upper(),r[oa].upper()
            if not v and 'hm_inferotherallele' in ix:v=r[ix['hm_inferotherallele']].upper()
            b=float(r[beta])
            if not np.isfinite(b):raise ValueError('Nonfinite beta')
            if not b or u==v or not re.fullmatch('[ACGT]+',u) or not re.fullmatch('[ACGT]+',v):continue
            yield int(c),int(r[pos]),u,v,b,r[rs] if rs is not None else '.'

def ad_hits(path, candidates):
    hits,overlap=set(),set()
    if not path:return hits,overlap
    with textfile(path) as f:
        h=f.readline().strip().lstrip('#').upper().split()
        j=next(i for i in ('P','PVAL','P_VALUE','P_VALUE_GWAS') if i in h)
        r=next((h.index(k) for k in ('RSID','SNP','ID') if k in h),None)
        p=h.index(j)
        c=next((h.index(k) for k in ('CHR','CHROM') if k in h),None)
        b=next((h.index(k) for k in ('BP38','BP','POS') if k in h),None)
        alleles=next(((h.index(a),h.index(z)) for a,z in [('EA','NEA'),('A1','A2'),('REF','ALT')] if a in h and z in h),None)
        if r is None and (c is None or b is None or not alleles):raise ValueError('No AD GWAS variant key')
        ids={s:k for k,s in candidates.items() if re.fullmatch('rs[0-9]+',s)}
        if len(ids)!=sum(bool(re.fullmatch('rs[0-9]+',v)) for v in candidates.values()):raise ValueError('Ambiguous AD rsID')
        for l in f:
            x=l.split()
            if not x or x[p].upper() in ('NA','.','NAN'):continue
            if c is not None and b is not None and alleles and x[b].isdigit():
                ch=x[c].lower().removeprefix('chr')
                if not ch.isdigit():continue
                k=(int(ch),int(x[b]),*sorted(x[i].upper() for i in alleles))
            else:k=ids.get(x[r]) if r is not None else None
            if k not in candidates:continue
            pv=float(x[p])
            if not 0<=pv<=1:raise ValueError('Invalid AD p value')
            overlap.add(k)
            if pv<1e-5:hits.add(k)
    return hits,overlap

def rsmap(path):
    """Unique forward-strand rsID -> GRCh38 autosomal biallelic loci."""
    with textfile(path) as h:
        header=h.readline().strip().lstrip('#').upper().split()
        i,j,k,a,b=[header.index(t) for t in ('RSID','CHR','BP38','REF','ALT')]
        out={}
        for line in h:
            if not line.strip():continue
            tokens=line.split()
            c=tokens[j].lower().removeprefix('chr')
            if not c.isdigit() or not 1<=int(c)<=22:continue
            name=tokens[i]
            if not re.fullmatch('rs[0-9]+',name):continue
            pos=int(tokens[k])
            m,n=tokens[a].upper(),tokens[b].upper()
            if pos<=0 or m==n or not re.fullmatch('[ACGT]+',m+n):
                out[name]=None;continue
            key=int(c),pos,m,n
            out[name]=key if out.get(name,key)==key else None
    return out

def finngen_weights(path,mapping,counters):
    """Published-style headerless rsid effect_allele weight. Reject ambiguous identifiers."""
    with textfile(path) as h:
        for line in h:
            if not line.strip():continue
            name,u,w=line.split()
            if not re.fullmatch(r'rs[0-9]+',name):raise ValueError('Require headerless rsID EA beta in '+str(path))
            w=float(w);u=u.upper()
            if not np.isfinite(w):raise ValueError('Bad weight')
            if not w:continue
            key=mapping.get(name)
            if key is None or u not in key[2:]:
                counters[6]+=1;continue
            c,b,ref,alt=key
            yield c,b,u,alt if u==ref else ref,w,name

def make_scores(o,d,tmp,manifest):
    """One PVAR scan per chromosome. Score in bounded column batches, retaining PLINK sums."""
    m=pd.read_csv(manifest,sep='\t',dtype=str,keep_default_na=False)
    if not {'source','protein','platform','file','build'}<=set(m):raise ValueError('Check weights.tsv columns')
    if not m.source.isin(['OmicsPred','FinnGen']).all() or not m.build.isin(['38','GRCh38']).all():
        raise ValueError('Specify OmicsPred/FinnGen and GRCh38')
    m.protein=m.protein.str.upper()
    if getattr(o,'proteins',None):m=m[m.protein.isin(o.proteins)]
    if m.empty:return {},pd.DataFrame()
    if m.duplicated(['source','protein','platform']).any():raise ValueError('Duplicate manifest model')
    m['name']=m.protein+'@'+m.platform
    if not m.name.str.fullmatch('[A-Za-z0-9_.-]+@[A-Za-z0-9_.-]+').all():raise ValueError('Invalid protein or platform label')
    mapping=None
    keys=[];keep=tmp/'keep'
    keep.write_text('#IID\n'+'\n'.join(d.index)+'\n')
    pipes={c:(tmp/f'w{c}').open('w') for c in range(1,23)}
    try:
        for r in m.itertuples():
            f=manifest.parent/r.file
            j=len(keys)
            keys.append([r.source,r.name,0,0,0,0,0])
            fmt=getattr(r,'format','')
            if fmt=='rsid3':
                if r.source!='FinnGen':raise ValueError('rsid3 is for FinnGen only')
                if mapping is None:
                    mp=manifest.parent/'rsid38.tsv.gz'
                    mapping=rsmap(mp if mp.is_file() else manifest.parent/'rsid38.tsv')
                seq=finngen_weights(f,mapping,keys[j])
            elif fmt in ('','standard'):seq=weights(f)
            else:raise ValueError('Unknown weight format '+fmt)
            ad={} if r.protein=='MAN2B2' and r.source=='OmicsPred' and o.ad_gwas else None
            for c,b,u,v,w,rs in seq:
                if b<=0:raise ValueError('Bad position')
                print(b,u,v,w,j,file=pipes[c]);keys[j][2]+=1
                if ad is not None:ad[(c,b,*sorted((u,v)))]=(u,v,w,rs)
            if ad:
                hit,overlap=ad_hits(o.ad_gwas,{k:v[-1] for k,v in ad.items()})
                keys[j][4:6]=len(overlap),len(hit)
                if overlap:
                    t=len(keys);keys.append(['ADfiltered',r.name,0,0,len(overlap),len(hit),0])
                    for k,(u,v,w,rs) in ad.items():
                        if k not in hit:
                            print(k[1],u,v,w,t,file=pipes[k[0]]);keys[t][2]+=1
    finally:
        for pipe in pipes.values():pipe.close()
    del mapping
    scores=np.zeros((len(d),len(keys)))
    ids=None
    for c in pipes:
        f=tmp/f'w{c}'
        if not f.stat().st_size:continue
        model={}
        with f.open() as fh:
            for l in fh:
                b,u,v,w,j=l.split()
                row=model.setdefault((int(b),*sorted((u,v))),{})
                if int(j) in row:raise ValueError(f'Duplicate weight chr{c}:{b} for {j}')
                row[int(j)]=(u,float(w))
        pref=o.pfile/f'chr{c}'
        pvar=pref.with_suffix('.pvar')
        if not pvar.exists():pvar=Path(str(pvar)+'.zst')
        matched={};seen=set()
        with open_pvar(pvar) as h:
            for line in h:
                if line.startswith('#'):continue
                chrom,b,vid,ref,alt,*_=line.split(None,5)
                k=(int(b),*sorted((ref,alt)))
                if k not in model or vid=='.' or chrom.lower().removeprefix('chr')!=str(c):continue
                if k in seen or vid in matched:raise ValueError(f'Ambiguous variant {c}:{b}')
                seen.add(k)
                # Diploid ALT dosage. Dropping the per-model intercept does not change z-standardized scores.
                matched[vid]=(alt,{j:(w if u==alt else -w) for j,(u,w) in model[k].items()})
        del model,seen
        cols=sorted({j for _,v in matched.values() for j in v})
        for a in range(0,len(cols),o.batch):
            jj=cols[a:a+o.batch];use=set(jj)
            wt=tmp/'plink.weights'
            with wt.open('w') as h:
                print('ID','EA',*['s'+str(j) for j in jj],sep='\t',file=h)
                for vid,(alt,row) in matched.items():
                    if use.isdisjoint(row):continue
                    for j in use.intersection(row):keys[j][3]+=1
                    print(vid,alt,*[row.get(j,0) for j in jj],sep='\t',file=h)
            out=tmp/'plink'
            cmd=[o.plink,'--pfile',str(pref)]+(['vzs'] if pvar.suffix=='.zst' else [])
            cmd+=['--keep',str(keep),'--threads',str(o.cores),'--score',str(wt),'1','2',
                'header-read','cols=+scoresums','list-variants','--score-col-nums','3' if len(jj)==1 else '3-'+str(2+len(jj)),
                '--out',str(out)]
            subprocess.run(cmd,check=True,stdout=subprocess.DEVNULL)
            with (tmp/'plink.sscore.vars').open() as h,wt.open() as w:
                if {l.strip() for l in h} != {l.split()[0] for l in list_after_header(w)}:
                    raise ValueError('PLINK scored a different set of variants')
            z=pd.read_csv(tmp/'plink.sscore',sep='\t',dtype={'IID':str,'#IID':str}).rename(columns={'#IID':'IID'}).set_index('IID')
            if not z.index.is_unique or z.empty or not z.index.isin(d.index).all():raise ValueError('Unexpected PLINK IDs')
            if ids is None:ids=z.index
            if not ids.sort_values().equals(z.index.sort_values()):raise ValueError('PLINK participant sets differ')
            scores[:,jj]+=z.reindex(d.index)[['s'+str(j)+'_SUM' for j in jj]].to_numpy()
        del matched
    result={}
    for j,(src,name,total,n,_,_,unmapped) in enumerate(keys):
        if n and n/(total+unmapped)>=o.min_match:
            result.setdefault(src,{})[name]=scores[:,j]
    return {s:pd.DataFrame(v,index=d.index) for s,v in result.items()},pd.DataFrame(keys,columns=[
        'source','model','valid_weights','matched','AD_overlap','AD_removed','rsID_unmapped'])

def list_after_header(handle):
    next(handle)
    yield from handle
