"""Field et al. Science 2016. Fit one simulated SNP or read released UK10K scores."""
import io
import gzip
import zipfile
from contextlib import contextmanager
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import log_ndtr
import matplotlib.pyplot as plt

# Numerical inputs from yairf/SDS example.gamma_shapes, for the published example only.
SHAPE = np.array([[.05,2.33976583003775],[.07,2.31937154392106],[.10,2.28157492563870],
                  [.20,2.27638747388008],[.50,2.27545463561038],[.95,2.26734246977858]])


def fit(g,d):
    """Marginalize two gamma terminal lengths. Density = distance * L''(distance)."""
    if (len(g)!=len(d) or not np.isin(g,[0,1,2]).all() or (d<=0).any()
            or not np.isfinite(d).all() or len(np.unique(g))<2):
        raise ValueError("Invalid or uninformative singleton data")
    daf=np.mean(g)/2
    if not .05<=daf<=.95:
        raise ValueError("DAF outside the simulation grid")
    alpha=np.interp([1-daf,daf],*SHAPE.T)
    copies=np.stack([2-g,g],axis=1)
    shapes=copies*alpha
    def nll(log_mean):
        rates=alpha/np.exp(log_mean)
        den=d[:,None]+rates
        first=(shapes/den).sum(1)
        second=(shapes/den**2).sum(1)
        logdensity=np.log(d)+np.log(first**2+second)-(shapes*np.log1p(d[:,None]/rates)).sum(1)
        return -logdensity.mean()
    fits=[minimize(nll,np.log([1.e-6*k,1.e-6/k]),method="L-BFGS-B",
                   bounds=[(-28,-2)]*2,options={"ftol":1.e-14,"gtol":1.e-9}) for k in (.5,1,2)]
    solutions=[x for x in fits if x.success and np.isfinite(x.fun)]
    if not solutions:
        raise ValueError("SDS likelihood did not converge")
    best=min(solutions,key=lambda x:x.fun)
    if min(best.x)<=-27.99 or max(best.x)>=-2.01:
        raise ValueError("SDS optimum at a numerical boundary")
    return daf, np.exp(best.x), best.x[0]-best.x[1]


def example(cfg,dest,save,write):
    a=pd.read_table(cfg/"field2016_fig1.tsv.gz")
    g=a.derived_copies.to_numpy()
    d=((a.left_bp+a.right_bp)*a.observability).to_numpy()
    daf,means,raw=fit(g,d)
    n=np.bincount(g,minlength=3)
    if list(n)!=[288,1219,1493] or abs(raw-.4553)>.000051 or abs(daf-.7008)>.000051:
        raise ValueError("Reference example failed to reproduce")
    row=dict(source="Field_Fig1_simulation",N=len(g),DAF=daf,n0=n[0],n1=n[1],n2=n[2],
             mean_ancestral=means[0],mean_derived=means[1],rSDS=raw,author_rSDS=.4553)
    write([row],dest/"Fig1_Fit.tsv")
    fig,axes=plt.subplots(1,2,figsize=(10.1,3.9),gridspec_kw={"width_ratios":[2.05,1]})
    bins=np.geomspace(d.min()/1000*.99,d.max()/1000*1.01,33)
    colors=["#263746","#087A69","#175A86"]
    hist=[]
    for k,label in enumerate(("AA","AD","DD")):
        x=d[g==k]/1000
        count,_=np.histogram(x,bins)
        axes[0].stairs(100*count/len(x),bins,label=f"{label}  (n = {len(x):,})",color=colors[k],lw=1.7)
        hist.extend(dict(genotype=label,start_kb=u,end_kb=v,n=int(t),within_group_pct=100*t/len(x))
                    for u,v,t in zip(bins,bins[1:],count))
    write(hist,dest/"Fig1_Histogram.tsv")
    axes[0].set(xscale="log",xlabel="Distance spanning the focal SNP (kb)",ylabel="Individuals per log bin (%)")
    axes[0].legend(frameon=False,fontsize=9)
    axes[1].bar(["Ancestral","Derived"],means*1e6,color=colors[::2],width=.58)
    axes[1].set_ylabel("Mean terminal length (×10⁻⁶)")
    fig.subplots_adjust(left=.08,bottom=.21,top=.77,right=.98,wspace=.32)
    fig.text(.08,.895,f"Field et al. 2016    /    Fig. 1 simulation     •     raw SDS = {raw:.4f}",weight="bold",fontsize=15)
    fig.text(.08,.02,"Author-supplied simulation, 3,000 diploid individuals. No empirical UK10K inference.",fontsize=9)
    save(fig,dest/"Fig1_Simulation")
    return row


@contextmanager
def stream(p):
    if p.suffix.lower()==".zip":
        with zipfile.ZipFile(p) as z:
            choices=[k for k in z.namelist() if not k.startswith("__MACOSX/") and k.endswith((".tab",".tsv",".txt",".gz")) and "sds" in k.lower() and "readme" not in k.lower()]
            if len(choices)!=1:
                raise ValueError("Specify the individual UK10K .tab.gz file")
            with z.open(choices[0]) as raw:
                f=gzip.GzipFile(fileobj=raw) if choices[0].endswith(".gz") else raw
                with io.TextIOWrapper(f) as h:
                    yield h
    else:
        with (gzip.open if p.suffix in (".gz",".bgz") else open)(p,"rt") as h:
            yield h


def uk10k(path,dest,save,write):
    """Released scores have seven columns in hg19. Use native bins, no join to GRCh38."""
    cols=["chrom","bp","rsid","AA","DA","DAF","SDS"]
    peaks,observed=[],[]
    n=0
    with stream(path) as f:
        header=f.readline().strip().split()
        if len(header)!=7 or "sds" not in header[-1].lower():
            raise ValueError("Expected the 7-column Dryad file with SDS as final column")
        for a in pd.read_csv(f,sep=r"\s+",names=cols,dtype=str,chunksize=150000,keep_default_na=False):
            a["chrom"]=pd.to_numeric(a.chrom.str.replace("^chr","",regex=True))
            for key in ("bp","DAF","SDS"):
                a[key]=pd.to_numeric(a[key],errors="raise")
            if not (a.chrom.isin(range(1,23)) & (a.bp>0) & (a.bp%1==0) & a.DAF.between(0,1)
                    & np.isfinite(a.SDS) & a.AA.isin(list("ACGT")) & a.DA.isin(list("ACGT")) & a.AA.ne(a.DA)).all():
                raise ValueError("Unexpected UK10K data values, verify release and order of columns")
            a["bin"]=(a.bp-1)//50000
            a["absSDS"]=a.SDS.abs()
            n+=len(a)
            peaks.append(a.loc[a.groupby(["chrom","bin"]).absSDS.idxmax()])
            observed.append(a[a.rsid.isin(["rs4988235","rs12913832","rs16891982"])])
    if not peaks:
        raise ValueError("SDS file has no observations")
    p=pd.concat(peaks,ignore_index=True)
    p=p.loc[p.groupby(["chrom","bin"]).absSDS.idxmax()].sort_values(["chrom","bp"]).copy()
    p["minus_log10_P"]=-(np.log(2)+log_ndtr(-p.absSDS.to_numpy()))/np.log(10)
    p["locus"]=np.select([(p.chrom==2)&p.bp.between(135000000,138000000),
                          (p.chrom==6)&p.bp.between(25000000,35000000),
                          (p.chrom==10)&p.bp.between(49000000,51000000)],
                         ["LCT","MHC","WDFY4"],default="other")
    p=p.rename(columns={"bp":"bp_hg19"})
    write(p,dest/"Fig3_50kb_peaks_hg19.tsv")
    write(pd.concat(observed).rename(columns={"bp":"bp_hg19"}),dest/"Fig3_Sentinels_hg19.tsv")
    lead=p.sort_values("absSDS",ascending=False).drop_duplicates("locus")
    write(lead,dest/"Fig3_Regions_hg19.tsv")
    fig,ax=plt.subplots(figsize=(12,4))
    left=0
    ticks=[]
    for c,x in p.groupby("chrom"):
        xx=x.bp_hg19/1e6
        ax.scatter(left+xx,x.minus_log10_P,s=2.1,color="#175A86" if c%2 else "#7897A7",rasterized=True)
        for v in lead[(lead.chrom==c)&(lead.locus!="other")].itertuples():
            ax.annotate(v.locus,(left+v.bp_hg19/1e6,v.minus_log10_P),xytext=(0,6),textcoords="offset points",ha="center",fontsize=9)
        ticks.append((left+xx.max()/2,str(c)))
        left+=xx.max()+6
    ax.set_xticks(*zip(*ticks))
    ax.axhline(-np.log10(5e-8),color="#BB4B23",ls="--",lw=1)
    ax.set(xlabel="Chromosome",ylabel="−log₁₀ (two-sided P)",ylim=(0,max(10,p.minus_log10_P.max()+4)))
    ax.set_title(f"Field et al. 2016    /    Released UK10K scores    •    {n:,} SNPs    •    50 kb maxima",loc="left")
    save(fig,dest/"Fig3_UK10K")
    return {"released_SNPs":n,"autosomes_present":int(p.chrom.nunique()),
            "top_region":lead.locus.iloc[0],"max_abs_SDS":p.absSDS.max(),
            "coverage":"approximate_paper_scale" if 4_400_000<=n<=4_600_000 and p.chrom.nunique()==22 else "verify_file_size"}
