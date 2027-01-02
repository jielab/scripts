"""Frequency structure at fixed coordinates. Never infer REF counts from split ALT rows."""
from pathlib import Path
import argparse,os,tempfile,fcntl,subprocess,json
import numpy as np
import pandas as pd
from scipy.stats import t,binomtest
from storage import Folder,seal,sha,receipt,publish

KEY='chrom pos ref ALT1 ALT2'.split()
Z=1.959964
def require(ok,why):
    if not ok:raise ValueError(why)

def write(df,p):
    df.to_csv(p,index=False,sep='\t',float_format='%.13g',na_rep='NA')

def ci(estimate,deleted):
    n=len(deleted)
    if n<3 or not np.all(np.isfinite(deleted)):return np.nan,np.nan
    half=t.ppf(.975,n-1)*np.std(deleted)*np.sqrt(n-1)
    return estimate-half,estimate+half

def projection(p,y,v1,v2,c):
    """Quadratic form (or bilinear cross-product). All frequencies on [0,1]."""
    s=p+y
    vs=v1+v2+2*c
    A=vs/(s*(1-s))
    B=(y*y*v1+p*p*v2-2*p*y*c)/(p*y*s)
    total=v1/p+v2/y+vs/(1-s)
    np.testing.assert_allclose(A+B,total,rtol=1e-8,atol=1e-7)
    return A,B,total

def load_pairs(source,reich):
    loc=pd.read_table(source/'turnover_loci.tsv')
    audit=pd.read_table(reich/'ReichPairAudit.tsv')
    q=loc.merge(audit,on=KEY,validate='1:1')
    require(len(loc)==len(q)==len(audit) and q.status.eq('verified').all(),'Pair audit incomplete')
    for j in ['1','2']:
        q['d'+j]=q['recent_ALT'+j+'_pct']-q['early_ALT'+j+'_pct']
        q['v'+j]=q['d'+j]**2-q['ALT'+j+'_se']**2
        q['ok'+j]=q['matches'+j].eq(1)&q['FILTER'+j].isin(['PASS','.'])&np.isfinite(q['X'+j])
    for period in ['early','middle','recent']:
        q[period+'_sum']=q[period+'_ALT1_pct']+q[period+'_ALT2_pct']
    q['max_sum']=q[['early_sum','middle_sum','recent_sum']].max(axis=1)
    q['net']=q.d1+q.d2
    q['gap']=q.d2-q.d1
    q['cov_adj']=q.d1*q.d2-q.covariance_pp2
    for field,v in [('ALT1',q.d1),('ALT2',q.d2),('sum',q.net),('gap',q.gap)]:
        for suffix,r in [('change_pp',0),('lo95',-Z),('hi95',Z)]:
            np.testing.assert_allclose(q[field+'_'+suffix],v+r*q[field+'_se'],atol=1e-6,rtol=0)
    for fld,sign in [('sum',1),('gap',-1)]:
        np.testing.assert_allclose(q[fld+'_se']**2,q.ALT1_se**2+q.ALT2_se**2+2*sign*q.covariance_pp2,atol=1e-6)
    require(((q.net.abs()+Z*q.sum_se<1)==q['sum_95CI_inside_1pp']).all(),'Interval classification changed')
    q['joint']=q.ok1&q.ok2
    q['peak']=q[['X1','X2']].abs().max(axis=1)
    q['screen']=(q.d1*q.d2<0)&(q.d1.abs()>=5)&(q.d2.abs()>=5)&(q.net.abs()<=1)
    q['outside']=~((q.chrom=='chr6')&q.pos.between(25000000,35000000))
    return q

def components(q,cut=.01,weight='middle',corrected=True):
    def freq(j):
        if weight=='midpoint':return (q['recent_ALT'+j+'_pct']+q['early_ALT'+j+'_pct'])/200
        return q[weight+'_ALT'+j+'_pct']/100
    p,y=freq('1'),freq('2')
    m=(p>cut)&(y>cut)&(p+y<1-cut)
    r=q[m].copy()
    p,y=p[m],y[m]
    v1,v2,c=(r.v1,r.v2,r.cov_adj) if corrected else (r.d1**2,r.d2**2,r.d1*r.d2)
    r['merged'],r['within'],r['total']=projection(p,y,v1,v2,c)
    r['lost_single']=r.total-v1/(p*(1-p))
    return r

def angular(g):
    # Conditional geometry check. This is not a population history or neutral simulation.
    rows=[]
    u=g.d1.to_numpy()/100
    v=g.d2.to_numpy()/100
    p=(g.early_ALT1_pct+g.recent_ALT1_pct).to_numpy()/200
    y=(g.early_ALT2_pct+g.recent_ALT2_pct).to_numpy()/200
    for floor in [1e-8,.01,.05]:
        m=(np.minimum(p,y)>floor)&(p+y<1-floor)
        i=np.flatnonzero(m&(np.abs(u)>=.05)&(np.abs(v)>=.05))
        a,b=p[i,None],y[i,None]
        s=1-a-b
        L=np.sqrt(u[i,None]**2/a+v[i,None]**2/b+(u[i,None]+v[i,None])**2/s)
        r=np.sqrt(a*(1-a))
        z=-a*b/r
        for steps in (8192,32768):
            angle=(np.arange(steps)+.5)*np.pi/steps
            dx=L*r*np.cos(angle)
            dy=L*(z*np.cos(angle)+np.sqrt(b*(1-b)-z*z)*np.sin(angle))
            gate=(abs(dx)<=2*a)&(abs(dy)<=2*b)&(abs(dx+dy)<=2*s)&(abs(dx)>=.05)&(abs(dy)>=.05)
            valid=gate.sum(1)>0
            for tol in [.5,1,2,100]:
                ob=(u[i]*v[i]<0)&(abs(u[i]+v[i])<=tol/100)
                prob=((dx*dy<0)&gate&(abs(dx+dy)<=tol/100)).sum(1)[valid]/gate.sum(1)[valid]
                rows.append(dict(floor_pct=floor*100,angles=steps,eligible=m.sum(),both_large=len(i),unsupported=(~valid).sum(),
                    margin_pp=tol,observed=ob[valid].sum(),expected=prob.sum()))
    return pd.DataFrame(rows)

def analyse(q,tmp):
    h=q[q.outside].copy()
    g=h[h.local_order==1].copy()
    require(len(g)>0,'No eligible non-MHC pairs')
    rows=[];blocks=[]
    def ratio(label,frame,numer,denom,metric='within_share',scale=100):
        # Use only chromosomes contributing to this estimand.
        bb=pd.DataFrame(dict(chr=frame.chrom,num=numer,den=denom)).groupby('chr').sum()
        N,D=bb.sum()
        require(len(frame) and D>0,'Empty or non-positive total '+label)
        val=scale*N/D
        loo=scale*(N-bb.num)/(D-bb.den)
        lo,hi=ci(val,loo)
        rows.append(dict(panel=label,metric=metric,n=len(frame),chromosomes=len(bb),estimate=val,lo=lo,hi=hi))
        blocks.append(bb.assign(panel=label,metric=metric,deleted=loo).reset_index())
        return val,loo
    def part(name,x):return ratio(name,x,x.within,x.total)
    z=components(g)
    part('primary',z)
    ratio('primary',z,z.lost_single,z.total,'loss_ALT1_only')
    for name,sub in [('all_nonMHC',h),('incl_MHC',q[q.local_order==1]),('no_chr6',g[g.chrom!='chr6']),
            ('joint',g[g.joint]),('joint_X_le_5.45',g[g.joint&(g.peak<=5.45)]),('joint_X_lt_3',g[g.joint&(g.peak<3)]),
            ('under95',g[g.max_sum<95]),('sum_le_100',g[g.max_sum<=100]),('no_screen',g[~g.screen])]:
        part(name,components(sub))
    for cut in [.005,.02,.05]:part('floor_'+str(cut),components(g,cut))
    part('midpoint',components(g,weight='midpoint'))
    part('uncorrected',components(g,corrected=False))
    # Bounded square-root distance. Independent of middle weights, no noise subtraction.
    r=z[z.max_sum<=100].copy()
    def dist(x,y):return (np.sqrt(x)-np.sqrt(y))**2
    tot=dist(r.early_ALT1_pct,r.recent_ALT1_pct)+dist(r.early_ALT2_pct,r.recent_ALT2_pct)+dist(100-r.early_sum,100-r.recent_sum)
    merged=dist(r.early_sum,r.recent_sum)+dist(100-r.early_sum,100-r.recent_sum)
    ratio('Hellinger_raw',r,tot-merged,tot)
    freq=[]
    for a,b in zip([1,2,5,10,20],[2,5,10,20,100]):
        sub=z[(z.middle_ALT2_pct>a)&(z.middle_ALT2_pct<=b)]
        freq.append(part('ALT2_%d_%d'%(a,b),sub))
    if set(freq[-1][1].index)==set(freq[0][1].index):
        effect=freq[-1][0]-freq[0][0]
        lo,hi=ci(effect,freq[-1][1]-freq[0][1])
        rows.append(dict(panel='top_minus_bottom',metric='contrast_pp',n=((z.middle_ALT2_pct<=2)|(z.middle_ALT2_pct>20)).sum(),chromosomes=len(freq[0][1]),estimate=effect,lo=lo,hi=hi))
    ratio('all_ordered',g,g.v2,g.v1+g.v2,'raw_ALT2_share')
    for j in ['1','2']:
        v=g['v'+j]
        ratio('all_ordered',g,v,1.,'mean_sq_ALT'+j,1.)
    tests=[]
    for name,f in [('joint',g[g.joint]),('under95',g[g.joint&(g.max_sum<95)]),('no_chr6',g[g.joint&(g.chrom!='chr6')])]:
        ratio(name,f,f.X2.abs()-f.X1.abs(),1.,'abs_X2_minus_X1',1.)
        for th in [1.96,2.5,3,4,5.45]:
            x,y=f.X1.abs()>th,f.X2.abs()>th
            a,b=(x&~y).sum(),(~x&y).sum()
            tests.append(dict(panel=name,n=len(f),threshold=th,mean_abs_X1=f.X1.abs().mean(),mean_abs_X2=f.X2.abs().mean(),
                  ALT1=x.sum(),ALT2=y.sum(),ALT1_only=a,ALT2_only=b,both=(x&y).sum(),neither=(~x&~y).sum(),
                  opposite_both=(x&y&(f.X1*f.X2<0)).sum(),both_near_ceiling=(x&y&(f.max_sum>=95)).sum(),
                  nominal_discordance_p=binomtest(a,a+b).pvalue if a+b else np.nan))
    stability=[]
    for name,r in [('all',g),('screen',g[g.screen])]:
        for cut in [None,99,95,90]:
            f=r if cut is None else r[r.max_sum<cut]
            for margin in [.5,1,2,3]:
                stability.append(dict(panel=name,ceiling=cut,margin_pp=margin,n=len(f),point=(f.net.abs()<=margin).sum(),
                    precise95=(Z*f.sum_se<margin).sum(),median_half95=(Z*f.sum_se).median(),min_half95=(Z*f.sum_se).min(),
                    inside95=(f.net.abs()+Z*f.sum_se<margin).sum(),inside90=(f.net.abs()+1.644854*f.sum_se<margin).sum()))
    write(pd.DataFrame(rows),tmp/'Architecture.tsv')
    write(pd.concat(blocks),tmp/'Deletions.tsv')
    write(angular(g),tmp/'Geometry.tsv')
    write(pd.DataFrame(tests),tmp/'Selection.tsv')
    write(pd.DataFrame(stability),tmp/'Stability.tsv')
    write(z[KEY+['middle_ALT1_pct','middle_ALT2_pct','d1','d2','v1','v2','cov_adj','merged','within','total','lost_single','joint']],tmp/'Partition.tsv')
    fields=KEY+['early_sum','middle_sum','recent_sum','max_sum','d1','d2','net','sum_se','sum_lo95','sum_hi95','sum_95CI_inside_1pp','rsid1','rsid2','joint','X1','X2']
    write(g[g.screen][fields].sort_values('max_sum',ascending=False),tmp/'Examples19.tsv')

def geography(q,source,tmp,reich):
    """Disjoint regions avoid reusing middle-period individuals in a product."""
    df=pd.read_table(source/'turnover_regions.tsv')
    design=pd.read_table(source/'turnover_design.tsv')
    d=design[(design.design=='primary')&design.weight.notna()]
    w=d.groupby(d.group.str.split('|').str[0]).weight.sum()
    w=w[w>0]
    require(len(w)==5 and abs(w.sum()-1)<1e-7,'Check region design')
    g=q[q.outside].copy()
    idx=g.set_index(KEY).index
    def mat(df,field):
        return df.pivot(index=KEY,columns='region',values=field).reindex(idx)[w.index].to_numpy()
    x=[]
    for e in ['early','middle','recent']:
        a=mat(df,e+'_gap_pp')
        np.testing.assert_allclose(a@w.to_numpy(),g[e+'_gap_pp'],atol=1e-6)
        x.append(a)
    a,b=x[1]-x[0],x[2]-x[1]
    main=(g.local_order==1).to_numpy()
    pairs=[];by=[];deletes=[]
    def stats(arr,m):
        u=pd.Series(arr[m]).groupby(g.chrom.to_numpy()[m]).agg(['sum','size'])
        f=u['sum'].sum()/u['size'].sum()
        loo=(u['sum'].sum()-u['sum'])/(u['size'].sum()-u['size'])
        return f,*ci(f,loo),loo
    for i,z in enumerate(w.index):
        for j,l in enumerate(w.index):
            if i>=j:continue
            for epoch,v in [('early_middle',a),('middle_recent',b)]:
                r=np.corrcoef(v[main,i],v[main,j])[0,1]
                s,lo,hi,_=stats(v[:,i]*v[:,j],main)
                pairs.append(dict(first=z,second=l,period=epoch,n=main.sum(),r=r,cross=s,lo=lo,hi=hi))
    def cross(v,u,t):
        return ((v@t)*(u@t)-(v*u)@(t**2))/(t.sum()**2-(t**2).sum())
    weights=w.to_numpy()
    for label,m,t0 in [('primary',main,weights),('equal',main,np.ones(len(w))),('all_nonMHC',np.ones(len(g),bool),weights),
            ('no_chr6',main&g.chrom.ne('chr6').to_numpy(),weights),('no_screen',main&~g.screen.to_numpy(),weights),
            ('joint_X_le_3',main&(g.joint&(g.peak<=3)).to_numpy(),weights),
            ('joint_X_gt_3',main&(g.joint&(g.peak>3)).to_numpy(),weights)]+[('omit_'+r,main,weights*(w.index!=r)) for r in w.index]:
        early=cross(a,a,t0);late=cross(b,b,t0)
        for metric,v in [('first',early),('second',late),('difference',early-late),('adjacent',cross(a,b,t0))]:
            est,lo,hi,loo=stats(v,m)
            by.append(dict(panel=label,metric=metric,n=m.sum(),estimate=est,lo=lo,hi=hi))
            deletes.append(loo.rename('estimate').rename_axis('chrom').reset_index().assign(panel=label,metric=metric))
    write(pd.DataFrame(by),tmp/'Regional.tsv')
    write(pd.DataFrame(pairs),tmp/'RegionPairs.tsv')
    write(pd.concat(deletes),tmp/'RegionDeletions.tsv')
    if 'ReichByRegion.tsv' not in json.loads(receipt(reich,'ReichCheck').read_text())['outputs']:return
    raw=pd.read_table(reich/'ReichByRegion.tsv')
    bands=[]
    for epoch in ['early','middle','recent']:
        u,v=[mat(raw,epoch+'_ALT'+j) for j in ('1','2')]
        np.testing.assert_allclose(v-u,mat(df,epoch+'_gap_pp'),atol=1e-6)
        bands.append((u,v))
    p=g.middle_ALT1_pct.to_numpy()/100;y=g.middle_ALT2_pct.to_numpy()/100
    rows=[]
    for name,i,j in [('early_middle',0,1),('middle_recent',1,2),('early_recent',0,2)]:
        u,v=[bands[j][k]-bands[i][k] for k in range(2)]
        for label,t0 in [('primary',weights),('equal',np.ones(len(w)))]+[('omit_'+r,weights*(w.index!=r)) for r in w.index]:
            v1,v2,c=cross(u,u,t0),cross(v,v,t0),cross(u,v,t0)
            for floor in [.01,.02,.05]:
                m=main&(p>floor)&(y>floor)&(p+y<1-floor)
                A,B,T=projection(p[m],y[m],v1[m],v2[m],c[m])
                np.testing.assert_allclose((v1+v2-2*c)[m],cross(v-u,v-u,t0)[m],atol=1e-6)
                for metric,val in [('combined',A),('composition',B),('total',T)]:
                    r0=np.zeros(len(g));r0[m]=val
                    f,lo,hi,_=stats(r0,m)
                    rows.append(dict(panel=label,period=name,floor=floor,metric=metric,n=m.sum(),estimate=f,lo=lo,hi=hi))
    write(pd.DataFrame(rows),tmp/'RegionalPartition.tsv')

def build(source,reich,out):
    sm=Folder(source,'Source').meta
    rm=Folder(reich,'ReichCheck').meta
    require(sm['source_sha256']==rm['source_sha256'] and not rm['partial'],'Mismatched input for dated analysis')
    out.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out) as d:
        tmp=Path(d)
        q=load_pairs(source,reich)
        analyse(q,tmp)
        geography(q,source,tmp,reich)
        s=pd.read_table(source/'sampling.tsv')
        require(not s.duplicated(['rarer_AC','partner_AC_band']).any() and np.allclose(s.pool_only/s.sites,s.observed_fraction),'Sampling partition')
        write(s,tmp/'Strata.tsv')
        pooled=[]
        for k,f in list(s.groupby('rarer_AC'))+[('all',s)]:
            n=f.sites.sum();a=f.pool_only.sum()
            upper=np.average(f.expected_high,weights=f.sites)
            pooled.append(dict(AC=k,n=n,pool_only=a,observed=a/n,upper=upper,lower=np.average(f.expected_low,weights=f.sites),excess=a/n-upper))
        write(pd.DataFrame(pooled),tmp/'Pooling.tsv')
        seal(tmp,'Architecture',source_sha256=sm['source_sha256'],reich=sha(receipt(reich,'ReichCheck')),code=sha(Path(__file__)))
        publish(tmp,out,'Architecture')
    print((out/'Architecture.tsv').read_text(),flush=True)

def modern_table(v):
    """Use a symmetric common metric to separate concordant signal from cohort-specific differences."""
    frames=[]
    require(not v.duplicated(['chrom','pos','peer']).any(),'Duplicated modern site')
    for peer,f in v.groupby('peer'):
        p,y=[sum(f[k+j] for k in ['gE','gP','aE','aP'])/4 for j in ['1','2']]
        for cut in [.01,.02,.05]:
            m=(p>cut)&(y>cut)&(p+y<1-cut)
            if not m.any():continue
            d=f[m]
            a,b,c,e=[d[k+'P'+j]-d[k+'E'+j] for k in ['g','a'] for j in ['1','2']]
            for kind,v1,v2,cov in [('gnomAD',a*a,b*b,a*b),('All_of_Us',c*c,e*e,c*e),('cross',a*c,b*e,(a*e+b*c)/2)]:
                A,B,S=projection(p[m],y[m],v1,v2,cov)
                t0=pd.DataFrame(dict(chrom=d.chrom,merged=A,within=B,total=S,n=1)).groupby('chrom',as_index=False).sum()
                frames.append(t0.assign(peer=peer,cut=cut,estimate=kind))
    require(len(frames)>0,'No eligible modern contrasts')
    b=pd.concat(frames,ignore_index=True)
    out=[]
    for key,u in b.groupby(['peer','cut','estimate']):
        n,t0,b0=u.n.sum(),u.total.sum(),u.within.sum()
        val=100*b0/t0 if t0>0 else np.nan
        lo,hi=ci(val,100*(b0-u.within)/(t0-u.total).where(t0-u.total>0))
        out.append(dict(peer=key[0],cut=key[1],estimate=key[2],n=n,chromosomes=len(u),within_pct=val,lo=lo,hi=hi,total=t0))
    return pd.DataFrame(out),b

def modern(source,scan,out,cores):
    from concurrent.futures import ThreadPoolExecutor
    from cross_cohort_anchor import sources
    from integrated_modules import CHRS
    from turnover import fingerprint
    sm=Folder(source,'Source').meta
    gn,ao=[sources(scan,name,'ALL',CHRS) for name in ('gnomad','allofus')]
    here=Path(__file__).resolve().parent
    out.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out) as folder:
        tmp=Path(folder)
        target=tmp/'ready';target.mkdir()
        exe=tmp/'turnover';empty=tmp/'empty';empty.touch()
        subprocess.run(['bash',str(Path(__file__).resolve().parents[2]/'0f/0os.sh'),'--zlib-cxx',os.getenv('CXX') or 'g++','-O3','-std=c++17',str(here/'turnover_stream.cpp'),'-o',str(exe)],check=True)
        def run(c):
            t0=tmp/c;t0.mkdir()
            paths=[gn[c],ao[c]]
            before=[fingerprint(f) for f in paths]
            subprocess.run(list(map(str,[exe,c,*paths,empty,t0,t0/'counts.tsv'])),check=True)
            require(before==[fingerprint(f) for f in paths],'Shards changed '+c)
            print(f'Verified {c}',flush=True)
            return before,pd.read_table(t0/'counts.tsv')
        with ThreadPoolExecutor(max_workers=min(22,cores)) as pool:items=list(pool.map(run,CHRS))
        f=pd.concat([x[1] for x in items],ignore_index=True)
        orig=pd.read_table(source/'turnover_modern_blocks.tsv')
        b=orig[(orig.fold==1)&(orig.cut==.0001)].set_index(['chrom','peer']).shared
        n=f.groupby(['chrom','peer']).size()
        require(set(n.index)<=set(b.index) and n.reindex(b.index,fill_value=0).eq(b).all(),'Step 3 counts do not reproduce the frozen chromosome totals')
        results,blocks=modern_table(f)
        write(results,target/'Modern.tsv');write(blocks,target/'ModernBlocks.tsv')
        seal(target,'Modern',source_sha256=sm['source_sha256'],inputs=[x[0] for x in items],
             code={n:sha(here/n) for n in ['architecture.py','turnover_stream.cpp','avi_stream.cpp','../../0f/allele_frequency.hpp']})
        publish(target,out,'Modern')
        checked=Folder(out,'Modern').meta
        require({'Modern.tsv','ModernBlocks.tsv'} <= set(checked['outputs']),'Incomplete modern outputs')
        print(results.to_string(index=False))
        print(f'[allele3] Validated {receipt(out,"Modern")}',flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=['architecture','modern'])
    p.add_argument('--analysis-root',type=Path,default=os.getenv('ALLELE_ANALYSIS_ROOT'))
    p.add_argument('--cores',type=int,default=6)
    p.add_argument('--scan-root',type=Path,default=os.getenv('ALLELE_SUMMARY_STORE'))
    a=p.parse_args()
    root=a.analysis_root.resolve()
    base=root/'main/rank_gradient'
    lock=(base/'analysis.lock').open('a')
    fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    if a.action=='architecture':build(base/'source',base/'reich',root/'main/architecture')
    else:modern(base/'source',a.scan_root or __import__('product_paths').defaults()['summary'],root/'main/modern',a.cores)
