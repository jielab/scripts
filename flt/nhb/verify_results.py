"""Verify the aggregate export and compute paired post hoc comparisons. No participant data required."""
from pathlib import Path
import zipfile,io,json,hashlib,argparse
import numpy as np,pandas as pd
from scipy.stats import norm,chi2
from numpy.testing import assert_allclose as same
P=Path(__file__).resolve().parent

def holm(p,m=None):
    v=np.array(p);i=np.argsort(v);m=len(v) if m is None else m
    return np.minimum(1,np.maximum.accumulate(v[i]*(m-np.arange(len(i)))))[np.argsort(i)]
def qstats(s):
    r=s/np.sqrt(np.outer(s.diagonal(),s.diagonal()))
    c1,c0,t1,t0,g,n=np.eye(6)
    z=lambda x:x/np.sqrt(x@r@x)
    pref=z(z(c1-c0)+z(t1-t0))
    like=z(z(c1+c0)+z(t1+t0))
    vals=(r[:4,5]-r[:4,4]).tolist()
    pc,pn,mc,mn=pref@r@g,pref@r@n,like@r@g,like@r@n
    return np.array(vals+[sum(vals[:2]),sum(vals[2:]),pn-pc,mn-mc,(pn-pc)-(mn-mc),pc,pn,mc,mn,sum(vals[2:])-sum(vals[:2])])
def delta(s,v):
    # V uses the lower triangle, column by column. Independently check by central differences.
    grad=[]
    for j in range(6):
        for i in range(j,6):
            E=np.zeros((6,6));h=1.e-6
            E[i,j]=E[j,i]=h
            grad.append((qstats(s-2*E)-8*qstats(s-E)+8*qstats(s+E)-qstats(s+2*E))/(12*h))
    g=np.array(grad)
    return qstats(s),np.sqrt(np.diag(g.T@v@g))
def paired(b):
    # All four regressions within a row use the same participants and model.
    # U,S are raw ratings, D=U-S, M=(U+S)/2. HC1 score contributions are linear in y.
    a=b.set_index(['model','exposure','outcome'])
    rows=[]
    for d in ['coffee','tea']:
        sds=[]
        for x in ('degree','reasoning','completion','effort'):
            u=a.loc[('rating_points',x,d+'_without')]
            s=a.loc[('rating_points',x,d+'_with')]
            raw=a.loc[('preference_points',x,d)]
            z=a.loc[('common_sample',x,d)]
            m=a.loc[('general_liking',x,d+'_mean')]
            assert len({u.n,s.n,raw.n,z.n,m.n})==1
            same(raw.beta,u.beta-s.beta,atol=2e-12)
            sd_D=raw.se/z.se
            se_M=np.sqrt((u.se**2+s.se**2)/2-raw.se**2/4)
            sd_M=se_M/m.se
            same(z.beta,raw.beta/sd_D,atol=2e-12)
            same(m.beta,(u.beta+s.beta)/(2*sd_M),atol=2e-12)
            sds.append([sd_D,sd_M])
            if x in ('degree','reasoning'):continue
            cov=(u.se**2-s.se**2)/(2*sd_D*sd_M)
            assert abs(cov)<=m.se*z.se
            se=np.sqrt(m.se**2+z.se**2-2*cov)
            diff=z.beta-m.beta
            rows.append(dict(drink=d,predictor=x,n=int(z.n),U=u.beta,S=s.beta,
                sd_difference=sd_D,sd_mean=sd_M,beta_preference=z.beta,beta_mean=m.beta,covariance=cov,
                difference=diff,se=se,lower=diff-1.959964*se,upper=diff+1.959964*se,
                p=2*norm.sf(abs(diff/se)),p_bound=2*norm.sf(abs(diff)/(z.se+m.se))))
        same(np.ptp(sds,axis=0),0,atol=1e-9)
    t=pd.DataFrame(rows)
    t['p_holm4']=holm(t.p);t['p_bound_holm4']=holm(t.p_bound)
    return t
def review(src,out):
    out.mkdir(parents=True,exist_ok=True)
    with zipfile.ZipFile(src) as z:
        assert not z.testzip()
        status=json.loads(z.read('status.json'))
        assert status['complete'] and status['gwas_adjustments']==[]
        read=lambda f,**kw:pd.read_csv(io.BytesIO(z.read(f+'.csv')),float_precision='round_trip',**kw)
        s=read('six_S',index_col=0);v=read('six_V',header=None).to_numpy()
        assert list(s)==list(s.index)==['G741','G740','G858','G857','Cog','NonCog']
        assert np.min(np.linalg.eigvalsh(s))>0 and np.min(np.linalg.eigvalsh(v))>=-1e-13
        calc,se=delta(s.to_numpy(),v)
        six=read('six_tests')
        assert six.contrast.to_list()==['G741','G740','G858','G857','coffee_asymmetry','tea_asymmetry','preference','overall','specificity']
        same(six.estimate,calc[:9],atol=1e-12);same(six.se,se[:9],atol=1e-10)
        c=pd.DataFrame(dict(estimate=calc,se=se,lower=calc-1.959964*se,upper=calc+1.959964*se),index=six.contrast.tolist()+['pref_Cog','pref_NonCog','mean_Cog','mean_NonCog','asymmetry_tea_minus_coffee'])
        c.index.name='contrast'
        c.to_csv(out/'Six_trait_recalculation.csv')
        # Post hoc comparison of the two asymmetries. Do not infer heterogeneity from separate tests.
        expanded=c.iloc[[*range(9),-1]].copy()
        expanded['p']=2*norm.sf(abs(expanded.estimate/expanded.se))
        expanded['p_holm_10']=holm(expanded.p)
        same(expanded.estimate.iloc[-1],six.estimate.iloc[5]-six.estimate.iloc[4],atol=1.e-12)
        expanded.to_csv(out/'Six_trait_expanded.csv')
        print('Additional comparison',expanded.iloc[-1].to_dict())
        bh=read('behaviour');g=read('variants');o=read('odor_genotypes')
        qc=read('variant_qc');ld=read('leads');hm=read('six_panel')
        assert hm.n_common.nunique()==1 and len(hm)==6
        assert len(bh)==56 and len(g)==120 and len(qc)==12 and len(ld)==8
        assert not g.duplicated(['exposure','outcome']).any()
        assert bh.status.eq('ok').all() and g.status.eq('ok').all() and qc.status.eq('ok').all()
        assert g.exposure.map(qc.set_index('SNP').alt).eq(g.alt).all()
        assert not set(ld.SNP).difference(qc.SNP)
        for r in ld.itertuples():
            row=qc.set_index('SNP').loc[r.SNP]
            assert row.chrom==r.CHR and row.position==r.POS and {row.ref,row.alt}=={r.EA,r.NEA}
            k=dict(G740='coffee_with',G741='coffee_without',G738='coffee',G855='tea',G858='tea_without',G857='tea_with').get(r.trait)
            if k:
                ob=g.query("outcome==@k and exposure==@r.SNP").beta.item()
                assert r.oriented_beta*(1 if row.alt==r.EA else -1)*ob>0
        for f in [bh,g,six]:
            x=f['beta'] if 'beta' in f else f['estimate']
            same(f.p,2*norm.sf(abs(x/f.se)),rtol=1.e-9)
            same(f.lower,x-1.959964*f.se,atol=1.e-10);same(f.upper,x+1.959964*f.se,atol=1.e-10)
        for _,f in bh.groupby('family'):same(f.p_holm,holm(f.p))
        same(g.p_holm,holm(g.p,130));same(six.p_holm,holm(six.p))
        for q in o.itertuples():
            m=np.array([[q.se_het**2,q.covariance],[q.covariance,q.se_alt_alt**2]])
            ab=np.array([q.beta_het,q.beta_alt_alt])
            same(q.p,chi2.sf(ab@np.linalg.inv(m)@ab,2))
            assert q.n==q.n_ref_ref+q.n_het+q.n_alt_alt
        same(o.p_holm,holm(o.p))
        p=paired(bh);p.to_csv(out/'Task_preference_vs_mean.csv',index=False)
        print(p[['predictor','drink','n','beta_preference','beta_mean','difference','lower','upper','p_holm4','p_bound_holm4']].to_string(index=False))
        print(c.tail(4))
        audit=dict(source=src.name,genetic_tests=len(six),additional_genetic_comparisons=1,common_snps=int(hm.n_common.iloc[0]),max_se_discrepancy=float(abs(six.se-se[:9]).max()),behaviour_models=len(bh),new_paired_tests=len(p),tested_snps=len(qc),missing_info=int(qc['info'].isna().sum()),lead_traits=len(ld),unique_leads=int(ld.SNP.nunique()),snp_tests=len(g),snp_holm_family=130,snp_holm_significant=int(g.p_holm.lt(.05).sum()),two_df_tests=len(o),individual_data_refit=False)
        (out/'Audit.json').write_text(json.dumps(audit,indent=2))
        print(audit)
if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('source',type=Path,nargs='?',default=P/'Source_Data_NonCog.zip')
    a.add_argument('dest',type=Path,nargs='?',default=P/'Derived')
    p=a.parse_args()
    review(p.source,p.dest)
