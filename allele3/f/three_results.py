"""Fixed estimands and manuscript tables. Inputs use positive non-reference AF ranks."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.stats import hypergeom
from rank_gradient import jk, correct, tab, sha

AGES=["oldest","early","middle","recent","modern"]
LABELS=["8–10","5–8","2–5","0–2","Modern"]
SUPPORT=["oldest_support","early_support","oldest_two_sources","early_two_sources"]
KEY=["chrom","pos","ref","base"]
H3=["region","family","tract","herv"]


def validate_sites(z):
    bad=z.duplicated(KEY) | ~z.ref.isin(list("ACGT")) | ~z.base.isin(list("ACGT")) | z.ref.eq(z.base)
    bad |= ~z["rank"].isin([2,3]) | z["rank"].gt(z.k) | ~z.k.isin([2,3]) | z.pos.le(0)
    if bad.any() or z.duplicated(["chrom","pos","rank"]).any():
        raise ValueError("Invalid or ambiguous GRCh38 allele identity")
    z=z.copy()
    for age in AGES:
        n=z[age+"_called"]
        c=z[age+"_carriers"]
        if (n.isna() | c.isna() | (n<0) | (c<0) | (c>n) | (n%1!=0) | (c%1!=0)).any():
            raise ValueError("Invalid carrier counts")
    for k in AGES[:2]:
        for suffix,verify in [("_support",(z[k+"_regions"]>=2)&(z[k+"_carriers"]>=5)),
                     ("_two_sources",(z[k+"_capture_carriers"]>=2)&(z[k+"_shotgun_carriers"]>=2))]:
            v=z[k+suffix]
            if (v.notna() & (v!=verify.astype(float))).any():
                raise ValueError("Inconsistent ancient support flag: "+k+suffix)
    z["evaluable"]=z[SUPPORT].notna().all(axis=1)
    z["joint"]=z[SUPPORT].eq(1).all(axis=1).where(z.evaluable)
    z["sustained"]=(z.joint.eq(True)&(z[[k+"_carriers" for k in AGES[2:]]]>=5).all(axis=1)).where(
        z.evaluable & (z[[k+"_called" for k in AGES[2:]]]>=30).all(axis=1))
    return z


def ancient(z,matched,dest):
    z=validate_sites(z)
    rows=[]; rare=[]
    for rank in [2,3]:
        q=z[z["rank"]==rank]
        for label,group in [("all",q),("shared",q[q.support=="same_rank"]),
                            ("shared_no_chr6",q[(q.support=="same_rank")&(q.chrom!="chr6")]),
                            ("western_rank",q[q.both_Western_ranks==True])]:
            row=dict(rank=rank,panel=label,available=len(group))
            for key in SUPPORT+["joint","sustained"]:
                row[key+"_n"]=group[key].count()
                row[key]=int(group[key].sum())
            rows.append(row)
        panel=q[q.support=="same_rank"]
        if not len(panel):
            continue
        ns=panel[[k+"_called" for k in AGES]]
        # Apply a common sample size and a common locus set to all periods.
        size=int(min(143,ns.median().min()))
        if size<5:
            continue
        panel=panel[ns.ge(size).all(axis=1)]
        for k,lbl in zip(AGES,LABELS):
            n=panel[k+"_called"]; c=panel[k+"_carriers"]
            raw=(c>=5).mean()
            expected=hypergeom.sf(4,n.to_numpy(),c.to_numpy(),size)
            if len(expected):
                rare.append(dict(rank=rank,period=k,label=lbl,n_loci=len(panel),draw=size,
                             median_people=float(n.median()),observed=raw,standardized=expected.mean()))
    tab(rows,dest/"H1_support.tsv")
    if rare:
        tab(rare,dest/"H1_sample_size.tsv")
    tab(z,dest/"H1_bases.tsv")
    carrier_return(z,dest)
    matched=matched.copy()
    if matched.duplicated(["rank","design","measure"]).any():
        raise ValueError("Non-unique matched estimates")
    ok=matched.measure.ne("unavailable")
    if not np.allclose((matched.later-matched.ALT1)[ok],matched.estimate[ok],atol=1e-7,equal_nan=True):
        raise ValueError("H1 estimate mismatch")
    tab(matched,dest/"H1_matched.tsv")
    return z


def shape(d,dest,panel):
    """Fixed periods, no post-hoc search for the minimum. Descriptive frequencies only."""
    if d.empty:
        return
    if d.duplicated(KEY).any():
        raise ValueError("Duplicate trajectory")
    rows=[]
    for k in AGES:
        p=d[k+"_pct"]
        if (p.notna()&~p.between(0,100)).any():
            raise ValueError("Invalid frequency")
    for label,old,low,end in [("modern_return","early","recent","modern"),
                               ("middle_to_modern","early","middle","modern"),
                               ("deep_to_modern","oldest","middle","modern"),
                               ("ancient_only","early","middle","recent")]:
        valid=np.ones(len(d),bool)
        for k in (old,low,end):
            valid&=(d[k+"_called"]>=max(30,.95*d[k+"_called"].max()))&d[k+"_pct"].notna()
        gap=(np.minimum(d[old+"_pct"],d[end+"_pct"])-d[low+"_pct"]).where(valid)
        d[label+"_pp"]=gap
        for rank,v in d.groupby("rank"):
            test=gap.loc[v.index].dropna()
            for threshold in (1,2,5):
                rows.append(dict(panel=panel,rank=rank,contrast=label,start=old,trough=low,end=end,
                                 threshold_pp=threshold,n=len(test),valleys=int((test>threshold).sum()),
                                 percent=100*(test>threshold).mean()))
    # Endpoint sensitivity. The global catalogues are not ancestry-matched to the ancient panel.
    if {"AF","peer_AF"}.issubset(d):
        for col in ("AF","peer_AF"):
            if (~d[col].between(0,1)).any():
                raise ValueError("Invalid modern AF in same-rank series")
        modern=100*np.minimum(d.AF,d.peer_AF)
        d["both_pooled_pp"]=(np.minimum(d.early_pct,modern)-d.recent_pct).where(d.modern_return_pp.notna())
        if {"NFE_AF","EUR_AF","both_Western_ranks"}.issubset(d):
            western=100*np.minimum(d.NFE_AF,d.EUR_AF)
            d["both_western_pp"]=(np.minimum(d.early_pct,western)-d.recent_pct).where(
                                      d.modern_return_pp.notna()&d.both_Western_ranks.eq(True))
        out=[]
        for rank,v in d.groupby("rank"):
            for cmp in ("both_pooled_pp","both_western_pp"):
                if cmp not in v: continue
                for threshold in (1,2,5):
                    g=v.dropna(subset=["modern_return_pp",cmp])
                    a=g.modern_return_pp>threshold
                    b=g[cmp]>threshold
                    out.append(dict(rank=rank,modern_endpoint=cmp,threshold_pp=threshold,
                        n=len(g),modern_panel=int(a.sum()),both_catalogues=int(b.sum()),
                        all_three=int((a&b).sum())))
        tab(out,dest/"H1_modern_sensitivity.tsv")
    if "both_pooled_pp" in d and "joint" in d:
        d["all_three_1pp"]=(d.both_pooled_pp>1)&(d.modern_return_pp>1)
        d["early_and_all_three"]=d.all_three_1pp & d.joint.eq(True)
        d["minimum_change_pp"]=np.minimum(d.both_pooled_pp,d.modern_return_pp)
        shortlist=d[d.early_and_all_three].sort_values("minimum_change_pp",ascending=False)
        tab(shortlist,dest/"H1_priorities.tsv")
    tab(rows,dest/"H1_return.tsv")
    tab(d,dest/"H1_trajectories.tsv")
    cols=KEY+["rank"]+[k+"_pct" for k in AGES]+["modern_return_pp"]
    cols += [x for x in ["AF","peer_AF","both_pooled_pp","both_western_pp"] if x in d]
    tab(d.loc[d.modern_return_pp>1,cols].sort_values("modern_return_pp",ascending=False),
        dest/"H1_return_candidates.tsv")


def archived_trajectories(src,z,dest):
    p=src/"TimePairCounts.csv"
    if not p.is_file():
        return
    x=pd.read_csv(p)
    link=z[(z.support=="same_rank")&(z["rank"]==2)&(z.k==2)]
    cross=KEY+["rank"]+[k+v for k in AGES for v in ("_called","_carriers")]
    x=x.rename(columns={"ALT2":"base"}).merge(link[cross],how="left",on=KEY,validate="1:1")
    if x["rank"].isna().any():
        raise ValueError("Paired archive and rank panel disagree")
    for k in AGES:
        n=x[k+"_AN"]; c=x[k+"_ALT2_AC"]; first=x[k+"_ALT1_AC"]
        if ((n<=0)|(n%2!=0)|(first<0)|(c<0)|(first+c>n)|(first%1!=0)|(c%1!=0)).any():
            raise ValueError("Incompatible archived allele counts")
        if ((n!=2*x[k+"_called"])|(c<x[k+"_carriers"])|(c>2*x[k+"_carriers"])).any():
            raise ValueError("Archived carriers disagree with allele counts in "+k)
        x[k+"_pct"]=100*c/n
        x[k+"_called"]=n/2
    cols=KEY+["rank"]+[k+s for k in AGES for s in ("_pct","_called")]
    series=[x[cols]]
    p=src/"Fig4_ALT3.csv"
    if p.is_file():
        later=pd.read_csv(p)
        later=later.merge(z.loc[(z["rank"]==3)&(z.support=="same_rank"),KEY],on=KEY,validate="1:1")
        series.append(later[cols])
    combined=pd.concat(series,ignore_index=True).merge(z[KEY+["AF","peer_AF","joint"]],on=KEY,validate="1:1")
    shape(combined,dest,"archived_K2_pairs_and_separate_K3_ALT3")


def compare_effects(blocks,dest):
    rows=[]
    for (contrast,measure),g in blocks.groupby(["contrast","measure"]):
        g=g[g.n>0]
        if not len(g):
            continue
        n=g.n.sum()
        if (g.wins+g.ties>g.n).any():
            raise ValueError("H2 count mismatch")
        for label,x in [("distance_gain",g.sum_other_distance-g.sum_ALT2_distance),
                        ("win_minus_half",g.wins+.5*g.ties-.5*g.n)]:
            with np.errstate(divide="ignore",invalid="ignore"):
                stat=jk(x.sum()/n,(x.sum()-x)/(n-g.n))
            supported=len(g)>=15 and g.n.max()/n<=.2
            if not supported:stat["p"]=np.nan
            rows.append(dict(contrast=contrast,measure=measure,statistic=label,n=int(n),chromosomes=len(g),
                             status="supported" if supported else "sparse",**stat))
    if rows:
        tab(correct(pd.DataFrame(rows)),dest/"H2_distances.tsv")
    tab(blocks,dest/"H2_chromosomes.tsv")


def contexts(c,dest):
    if c.duplicated(["design","comparison","measurement"]).any():
        raise ValueError("Duplicate context contrast")
    if not np.allclose(c.left-c.right,c.estimate,atol=1e-7):
        raise ValueError("Context estimate mismatch")
    h2=c[c.design=="affinity"]
    h3=c[c.design.isin(H3)]
    if len(h2):tab(h2,dest/"H2_affinity.tsv")
    if len(h3):
        tab(h3,dest/"H3_regions.tsv")
        fourth=h3[(h3.measurement=="two_same_extras_1e4")&(h3.design!="family")].copy()
        if len(fourth):
            fourth["per_100000_exposed"]=1e5*fourth.left
            fourth["per_100000_control"]=1e5*fourth.right
            tab(correct(fourth,out="q_fourth"),dest/"H3_fourth.tsv")
    additional=c[c.design.str.startswith("balance_")]
    if len(additional):tab(additional,dest/"Supplement_balance.tsv")


def finalize(dest,source,info):
    rows=[]
    def add(key,family,endpoint,left,right,w,unit,p,lo,hi,status):
        rows.append(dict(hypothesis=family,endpoint=key,contrast=endpoint,weight=w,left=left,right=right,
            estimate=left-right,ci_low=lo,ci_high=hi,unit=unit,p=p,status=status))
    p=dest/"H1_matched.tsv"
    if p.is_file():
        d=pd.read_table(p)
        for v in d[(d.design=="concordant_both")&(d["rank"]==2)&
                   d.measure.isin(["oldest_support","joint_ancient","dip_1pp","return_modern_1pp"])].itertuples():
            add(v.measure,"H1","ALT2 minus matched ALT1",v.later*100,v.ALT1*100,v.weight,"pp",
                v.p,100*v.lo,100*v.hi,v.status)
    p=dest/"H2_affinity.tsv"
    if p.is_file():
        for v in pd.read_table(p).query("measurement=='higher_observed'").itertuples():
            add("ALT1_affinity","H2","Higher candidate closer minus lower closer",v.left*100,v.right*100,
                v.weight,"pp",v.p,100*v.lo,100*v.hi,v.status)
    p=dest/"H3_regions.tsv"
    if p.is_file():
        for v in pd.read_table(p).query("measurement=='same_extra_1e4' and design!='family'").itertuples():
            add(v.comparison,"H3","exposed minus matched control",v.left*1e5,v.right*1e5,
                v.weight,"sites per 100,000 anchors",v.p,1e5*v.lo,1e5*v.hi,v.status)
    if not rows:
        raise ValueError("No evaluable hypothesis contrasts")
    main=correct(pd.DataFrame(rows))
    tab(main,dest/"Main_Results.tsv")
    status=[dict(hypothesis=h,estimated=int((main.hypothesis==h).sum()),
                 inferential=int(((main.hypothesis==h)&main.p.notna()).sum())) for h in ["H1","H2","H3"]]
    tab(status,dest/"Coverage.tsv")
    inputs=dict(source=source,parameters=info,files={f.name:sha(f) for f in sorted(dest.glob("*.tsv"))})
    (dest/"manifest.json").write_text(json.dumps(inputs,default=str,indent=2)+"\n")


def archive(src,dest):
    if src is None:
        raise ValueError("Give an explicit --source-data path")
    def read(name):
        return pd.read_csv(src/(name+".csv"))
    z=ancient(read("Fig4_CarrierBasis"),read("Fig4_AncientMatched"),dest)
    contexts(read("Fig3_Context"),dest)
    archived_trajectories(src,z,dest)
    for name in ("S1_Census","Pooling","TimeOrder","Reich_QC","Fig1_Transfer","Architecture","Selection",
                 "Fig2_Residual","FigS3_Thresholds","AnalysisStatus","Fig4_Epochs","S1_Atlas"):
        if (src/(name+".csv")).is_file():
            tab(read(name),dest/("Supplement_"+name+".tsv"))
    if (src/"Fig2_Gradient.csv").is_file():
        t=read("Fig2_Gradient")
        tab(t[(t.stratum=="all")&t.measure.isin(["PHRED","AVI_RAW","SPLICE_abs"])],dest/"Supplement_rank_effects.tsv")
    hashed={p.name:sha(p) for p in sorted(src.glob("*.csv"))}
    finalize(dest,"archived_tables",dict(source_dir=src.name,source_hashes=hashed,scope="Archived matched estimates and re-counted carrier/trajectory summaries",
                raw_genotypes=False,stability="unavailable",signed_molecular_profiles="unavailable"))


def carrier_return(z,dest):
    """One row per assayed nucleotide. IUT for the two arms, BH across ranks together."""
    v=z[z.support.eq("same_rank")].copy()
    times=["early","recent","modern"]
    for k in times:
        v=v[v[k+"_called"]>=30]
    if v.empty:
        return
    cols=KEY+["rank"]+[k+s for k in AGES for s in ("_carriers","_called")]
    d=v[cols].copy()
    for k in AGES:
        d[k+"_carrier_pct"]=100*d[k+"_carriers"]/d[k+"_called"].replace(0,np.nan)
    x=d.recent_carriers; n=d.recent_called
    for k in ("early","modern"):
        y=d[k+"_carriers"]; m=d[k+"_called"]
        d["p_"+k]=hypergeom.cdf(x,m+n,x+y,n)
    d["p"]=np.maximum(d.p_early,d.p_modern)
    d["depth_pp"]=np.minimum(d.early_carrier_pct,d.modern_carrier_pct)-d.recent_carrier_pct
    tab(correct(d).sort_values("p"),dest/"H1_carrier_screen.tsv")
