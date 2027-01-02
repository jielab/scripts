"""Offline paper controls for allele3. See 0.replicate.sh for the command line."""
from __future__ import annotations

import argparse
import contextlib
import fcntl
import json
import os
import sys
import tempfile
import traceback
from collections import defaultdict
from pathlib import Path
from types import SimpleNamespace

HERE = Path(__file__).resolve().parent
CFG = HERE.parent / "config"
sys.path.insert(0, str(HERE.parents[1] / "0f"))
MODULES = ("reich", "willerslev", "sds")
DRYAD = "SDS_UK10K_n3195_release_Sep_19_2016.tab.gz"
# All plotted positions are GRCh38. Position-only joins are never used for counting.
# Base order is other, counted. The counted base may be REF.
REICH = {
    "rs3891176": ("HLA-DQB1", 6, 32666541, "C", "A"),
    "rs8176746": ("ABO", 9, 133255935, "G", "T"),
    "rs11803731": ("TCHH", 1, 152110849, "A", "T"),
    "rs34536443": ("TYK2", 19, 10352442, "G", "C"),
    "rs3135388": ("HLA-DRB1", 6, 32445274, "G", "A"),
    "rs1800562": ("HFE", 6, 26092913, "G", "A"),
}
OTHER = {
    "rs4988235": ("MCM6 / LCT", 2, 135851076, "G", "A"),
    "rs174546": ("FADS1", 11, 61802358, "T", "C"),
    "rs174581": ("FADS2", 11, 61839211, "A", "G"),
    "rs174576": ("FADS cluster", 11, 61836038, "A", "C"),
    "rs7747253": ("HLA-A / HLA-W", 6, 29952002, "C", "A"),
    "rs9267677": ("C2", 6, 31924864, "T", "C"),
}
MARKERS = {**REICH, **OTHER}
CENTERS = list(range(500, 9000, 1000))
BLUE, RED, GREEN, DARK = "#175A86", "#BB4B23", "#087A69", "#192B37"


def first(paths):
    return next((p for p in paths if p.is_file()), paths[0])


def options():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("run", "check", *MODULES))
    parser.add_argument("--out", type=Path, required=True)
    for key in ("ancient-dir", "pgen-prefix", "metadata", "hq", "selection",
                "source-data", "ars", "sds-file"):
        parser.add_argument("--"+key, type=Path)
    a = parser.parse_args()
    if a.source_data and any((a.ancient_dir, a.pgen_prefix, a.metadata, a.hq, a.selection)):
        parser.error("--source-data and PGEN input overrides are mutually exclusive")
    env = os.environ
    root = a.ancient_dir or Path(env["ALLELE_ANCIENT_DIR"])
    files = root / "files"
    def setting(k, p):
        return Path(env[k]) if not a.ancient_dir and env.get(k) else p
    a.prefix = a.pgen_prefix or setting("PCA3D_PGEN_PREFIX", root/"38/ancient")
    a.hq = a.hq or setting("PCA3D_HQ_VARIANTS", files/"HighQualityVariants.tsv")
    a.manual_stats = bool(a.selection)
    a.selection = a.selection or setting("ALLELE_SELECTION_STATS", files/"Selection_Summary_Statistics_01OCT2025.tsv.gz")
    a.manual_meta = bool(a.metadata)
    a.metadata = a.metadata or first([setting("ALLELE_METADATA", root/"38/pca3d/tables/sample_metadata.tsv"),
                                     root/"38/pca3d/metadata/sample_metadata.tsv"])
    a.xlsx = files/"Nature.xlsx"
    a.sds_required = bool(a.sds_file)
    a.sds_file = a.sds_file or first([p / n for p in (files, Path(env["DIR_FILES"])/"sds",
                                                      Path(env["DIR_GEN"])/"sds")
                                      for n in (DRYAD, "UK10K-SDS-values.zip")])
    a.mode = "archived_counts" if a.source_data else "PGEN"
    return a


def inputs(a):
    if a.source_data:
        for f in ("Reich_Leads", "Reich_Windows", "FigS1_Comparison", "Reich_LD", "S3_Panel"):
            yield f, a.source_data/(f+".csv")
    else:
        for ext in (".pgen", ".psam", ".pvar"):
            f = Path(str(a.prefix)+ext)
            yield ext[1:], first([f, Path(str(f)+".zst")]) if ext == ".pvar" else f
        yield "metadata", a.metadata
        yield "metadata_fallback", a.xlsx
        yield "HQ", a.hq
        yield "selection", a.selection
    if a.ars:
        yield "ARS", a.ars
    yield "SDS_simulation", CFG/"field2016_fig1.tsv.gz"
    yield "SDS_UK10K", a.sds_file


def describe(a):
    print("Output    ", a.out)
    for label, path in inputs(a):
        print(f"{label:20s} {'found' if path.is_file() else 'absent':7s} {path}")
    print("Optional: UK10K from https://doi.org/10.5061/dryad.kd58f and 2024 ancestry-specific ARS.")
    print("No network access or job submission.")


def write(data, path):
    pd.DataFrame(data).to_csv(path, sep="\t", index=False, na_rep="NA", float_format="%.12g")


def save(fig, p):
    fig.savefig(p.with_suffix(".png"), dpi=220, facecolor="white", bbox_inches="tight")
    fig.savefig(p.with_suffix(".pdf"), facecolor="white", bbox_inches="tight")
    plt.close(fig)


def check_counts(d):
    """Always recompute frequencies from AC and n. Missing calls are not reference."""
    d = d.copy()
    n, k = d.n.astype(float), d.AC.astype(float)
    bad = (n.isna() != k.isna()) | (k < 0) | (n < 0) | (k > 2*n)
    for x in (n, k):
        bad |= x.notna() & (~np.isfinite(x) | (x % 1 != 0))
    if bad.any():
        raise ValueError("Invalid AC / diploid sample denominator")
    d["AN"] = n*2
    pct = 50*k/n.where(n > 0)
    if "local_pct" in d and not np.allclose(pct, d.local_pct, atol=1e-6, rtol=0, equal_nan=True):
        raise ValueError("Archived frequency does not equal AC / (2 n)")
    d["local_pct"] = pct
    return d


def references():
    r = pd.read_table(CFG/"akbari479_hg38.tsv", keep_default_na=False)
    w = pd.read_table(CFG/"akbari_windows.tsv", keep_default_na=False)
    f = pd.read_table(CFG/"akbari_fig3.tsv")
    if len(r) != 479 or r.panel_id.duplicated().any() or r.duplicated(["chrom","pos38"]).any():
        raise ValueError("Invalid lead list")
    if set(zip(w.panel_id, w.bp)) != {(i,t) for i in r.panel_id for t in CENTERS} or len(w)!=4311:
        raise ValueError("Invalid lead windows")
    if set(zip(f.rsid,f.bp)) != {(i,t) for i in REICH for t in CENTERS} or len(f)!=54:
        raise ValueError("Invalid Figure 3 reference")
    return r, w, f


def archived(a, ref, windows, fig3):
    """Only an explicit archive can activate this path. Never fall back to old counts."""
    def read(name, **kw):
        return pd.read_csv(a.source_data/(name+".csv"), **kw)
    leads = read("Reich_Leads", keep_default_na=False)
    keys = ["panel_id","chrom","pos38","from_base","to_base"]
    if len(leads)!=479 or len(ref.merge(leads, on=keys, validate="1:1")) != 479:
        raise ValueError("Archived panel does not match GRCh38 reference")
    if not np.allclose(leads.sort_values("panel_id").s_percent, ref.sort_values("panel_id").s_percent):
        raise ValueError("Archived signed selection coefficients mismatch")
    w = read("Reich_Windows")
    f = read("FigS1_Comparison")
    for x,y,col in [(w,windows,"panel_id"), (f,fig3,"rsid")]:
        if len(x)!=len(y) or len(x.merge(y,on=[col,"bp"],validate="1:1"))!=len(y):
            raise ValueError("Archived time windows do not match reference")
    w = check_counts(w)
    f = check_counts(f)
    y = f[["rsid","bp","n","AC","scope"]].copy()
    # Keep the 2024 metabolic loci tied to panel identity even if the rsID is missing in summary files.
    z = w[["panel_id","bp","n","AC"]].merge(ref[["panel_id","rsid"]], on="panel_id",validate="m:1")
    z = z[z.rsid.isin(OTHER) & z.n.notna()].copy()
    z["scope"] = "HQ"
    y = pd.concat([y,z[y.columns]],ignore_index=True)
    counts = read("S3_Panel").iloc[0].to_dict() if (a.source_data/"S3_Panel.csv").is_file() else {}
    ld = read("Reich_LD") if (a.source_data/"Reich_LD.csv").is_file() else None
    return y, w, leads, counts, ld, None


def anchor_counts(reader, index, pvar, samples, ages, anc, mod, ref, need_reich):
    import history as hist
    import allele_measurement as am
    targets = {("chr"+str(c),pos):rs for rs,(_,c,pos,_,_) in MARKERS.items()}
    raw = {k:[] for k in targets}
    verify = set(raw)
    if need_reich:
        verify.update(zip(ref.chrom, ref.pos38))
    safe = hist.safe_ref_sites(pvar, verify, raw)
    hq = set()
    for chrom in {c for c,p in raw}:
        pos = {p for c,p in raw if c==chrom}
        with (index/(chrom+".hq")).open() as stream:
            for line in stream:
                p38,p37,r,b,i = line.split()
                if int(p38) in pos:
                    hq.add((chrom,int(p38),r,b,int(i)))
    regions = np.array([s.get("region","unknown") for s in samples])
    series, status, regional = [], [], []
    for key,rs in targets.items():
        gene,c,pos,other,base = MARKERS[rs]
        row = dict(rsid=rs, gene=gene, chrom=c, pos38=pos, counted=base, raw_rows=len(raw[key]))
        status.append(row)
        if key not in safe:
            row["scope"] = "absent" if not raw[key] else "ambiguous"
            continue
        j,identifier,r,b,filt = raw[key][0]
        if {r,b}!={other,base} or filt not in (".","PASS"):
            row["scope"]="allele_or_filter_mismatch"
            continue
        scope = "HQ" if (*key,r,b,j) in hq else "outside_HQ_diagnostic"
        row.update(scope=scope, REF=r, ALT=b, allele_idx=int(b==base))
        plan=dict(status="assayed_pass", mode="pgen_allele", pvar_index=j, allele_idx=int(b==base))
        v = am.read_counted_dosage(reader,plan,len(samples))
        for bp in CENTERS+[9500,0]:
            group = (anc & (ages>=bp-500) & (ages<bp+500)) if bp else mod
            for region in (["all","N","SW","E","C","SE"] if rs=="rs3135388" and bp else ["all"]):
                mask = (group if region=="all" else group & (regions==region)) & (v>=0)
                item = dict(rsid=rs,bp=bp,scope=scope,n=int(mask.sum()),AC=int(v[mask].sum()))
                if region=="all":
                    series.append(item)
                else:
                    regional.append(dict(item,region=region))
    if not series:
        raise ValueError("No unique sentinel in this GRCh38 panel")
    return safe, pd.DataFrame(series), pd.DataFrame(status), pd.DataFrame(regional)


def marker_selection(a,tmp,index,reader,modern):
    """Reproduce the eligible X rows used by study2024 without a dependency on Reich LD."""
    import history as hist
    import allele_measurement as am
    if not a.selection.is_file() or modern.sum()!=503:return None
    hits=defaultdict(list)
    hist.pub_stats(a.selection,tmp,hits)
    # Same pre-clumping eligibility as history.extended. The comparison uses
    # all eligible rows, never lead status or a potentially stale Reich result.
    rows=[]
    for chrom in sorted({"chr"+str(v[1]) for v in OTHER.values()}):
        wanted={v[2] for v in OTHER.values() if "chr"+str(v[1])==chrom}
        high=hits[chrom]
        loc=hist.lookup(index/(chrom+".hq"),{x[0] for x in high})
        used=set()
        for pos,r,b,rs,x in high:
            if len(r)!=1 or len(b)!=1 or r not in "ACGT" or b not in "ACGT":continue
            matches=[z for z in loc[pos] if z[1]==r and z[2]==b]
            if len(matches)!=1 or matches[0][0] not in wanted:continue
            q,_,_,j=matches[0]
            if j in used:raise ValueError("Repeated LD candidate")
            used.add(j)
            dosage=am.read_counted_dosage(reader,dict(status="assayed_pass",mode="pgen_allele",
                      pvar_index=j,allele_idx=1),len(modern))[modern]
            if (dosage<0).any() or dosage.std()==0:continue
            rows.append(dict(chrom=chrom,pos38=q,REF=r,ALT=b,X=x))
    return pd.DataFrame(rows) if rows else None


def from_pgen(a, tmp, ref, need_reich):
    import history as hist
    from rank_gradient import compile_gradient
    import allele_measurement as am
    if a.prefix.name=="ancient" and (a.prefix.parent/"ancient.prepare.inprogress").exists():
        raise RuntimeError("Ancient panel incomplete. Finish 0.split_ancient.sh run first.")
    if Path(str(a.prefix)+".prepare.json").is_file():
        from analysis_integrity import require_prepared_panel
        require_prepared_panel(a.prefix)
    import pgenlib  # fail before the HQ scan if the environment is incomplete
    if not a.metadata.is_file() and not a.manual_meta and a.xlsx.is_file():
        from evolve import prepare_metadata
        meta = prepare_metadata(str(a.prefix)+".psam",a.xlsx,tmp/"metadata")
        a.metadata = Path(meta["metadata_path"])
    for p in (Path(str(a.prefix)+".pgen"),Path(str(a.prefix)+".psam"),a.metadata,a.hq):
        if not p.is_file():
            raise FileNotFoundError(p)
    if a.manual_stats and not a.selection.is_file():
        raise FileNotFoundError(a.selection)
    pvar = am.panel_pvar(a.prefix)
    os.environ.update(PCA3D_PGEN_PREFIX=str(a.prefix), ALLELE_METADATA=str(a.metadata),
                      PCA3D_HQ_VARIANTS=str(a.hq))
    prefix, people, ages, anc, mod = hist.sample_data()
    if any(s["age_scope"]=="metadata_missing" for s in people):
        raise ValueError("Incomplete sample_id to PSAM join")
    info = {}
    exe = tmp/"gradient"
    compile_gradient(HERE/"rank_gradient.cpp",exe)
    opt = SimpleNamespace(ancient="required",refresh=True)
    index = hist.prepare_index(opt,exe,tmp,info)
    counts = dict(info["index"]["counts"], ancient=int(anc.sum()), modern=int(mod.sum()),
                  n_psam=len(people), in_10k=int((anc & (ages<=10000)).sum()))
    print("Panel", counts,flush=True)
    leads = windows = ld = None
    with am.open_pgen_with_pvar(prefix+".pgen",pvar,len(people)) as reader:
        if reader.get_variant_ct()!=counts["n_pvar"] or reader.get_raw_sample_ct()!=len(people):
            raise ValueError("PGEN dimensions differ from PSAM/PVAR")
        safe, y, markers, regional = anchor_counts(reader,index,pvar,people,ages,anc,mod,ref,need_reich)
        if need_reich:
            hits,pub = defaultdict(list),defaultdict(list)
            _,stat = hist.pub_stats(a.selection,tmp,hits,pub)
            counts.update(stat)
            do_ld = bool(hits) and mod.sum()==503
            hist.extended(index,reader,len(people),ages,anc,mod,hits,pub,tmp,do_ld,safe)
            leads = pd.read_table(tmp/"Reich479.tsv",keep_default_na=False)
            windows = check_counts(pd.read_table(tmp/"Reich479Windows.tsv"))
            if (tmp/"ReichLD.tsv").is_file():
                ld = pd.read_table(tmp/"ReichLD.tsv")
        else:
            ld=marker_selection(a,tmp,index,reader,mod)
    return y, windows, leads, counts, ld, (markers,regional)


def audit_leads(raw, leads, ref, windows, dest):
    key = ["panel_id","bp"]
    obs = windows.merge(raw[key+["n","AC"]],on=key,how="left",validate="1:1")
    obs = check_counts(obs)
    obs["error_pp"] = obs.local_pct - obs.published_approx_pct
    obs["absolute_error_pp"] = obs.error_pp.abs()
    obs["complement_error_pp"] = (100-obs.local_pct-obs.published_approx_pct).abs()
    errors = obs.groupby("panel_id").agg(bins=("local_pct","count"),mae_pp=("absolute_error_pp","mean"),
                                      flipped_mae_pp=("complement_error_pp","mean")).reset_index()
    result = ref.drop(columns=["pos37"]).merge(errors,validate="1:1")
    cols = ["panel_id","match"] + (["file_X"] if "file_X" in leads else [])
    result = result.merge(leads[cols],on="panel_id",validate="1:1")
    result["orientation_alert"] = (result.bins==9) & (result.flipped_mae_pp < result.mae_pp)
    for label,centres in [("early",[5500,6500,7500]),("late",[500,1500])]:
        part = obs[obs.bp.isin(centres)].groupby("panel_id")
        sums = part[["n","AC"]].sum(min_count=len(centres))
        pct = (50*sums.AC/sums.n.where(sums.n>0)).where(part.local_pct.count()==len(centres))
        result[label+"_pct"] = result.panel_id.map(pct)
    result["delta_pp"] = result.late_pct-result.early_pct
    agree = result.delta_pp * result.s_percent
    result["direction"] = np.select([agree>0,agree<0,agree==0],
                                    ["same","opposite","flat"],default="unavailable")
    if "file_X" in result:
        x = pd.to_numeric(result.file_X,errors="coerce").abs()
        result["absX_difference"] = x-result.absX
        result["absX_match"] = np.where(x.isna(),"unavailable",
                                         np.where(result.absX_difference.abs()<=.005001,"same","different"))
    ok = result.bins.eq(9)
    if not (result.match.eq("measured")==ok).all():
        print("Review sample completeness for measured leads without nine periods",file=sys.stderr)
    if (ok & ~result.match.eq("measured")).any():
        raise ValueError("Frequencies present for a lead marked unmeasured")
    write(result,dest/"LeadChecks.tsv")
    write(obs,dest/"LeadWindows.tsv")
    out = dict(reference_leads=len(result), complete_9_bins=int(ok.sum()),
        evaluable_windows=int(obs.local_pct.count()), median_lead_MAE_pp=result.loc[ok,"mae_pp"].median(),
        direction_n=int(agree.notna().sum()), same_direction=int((agree>0).sum()),
        orientation_alerts=int(result.orientation_alert.sum()))
    if "file_X" in result:
        out.update(X_pairs=int(x.count()), absX_agree_rounding=int(result.absX_match.eq("same").sum()))
    return out


def ld_check(ld, dest):
    if ld is None or not len(ld):
        return {"LD":"not_available"}
    for k in ["lead","published_exact"]:
        if not ld[k].isin([True,False]).all():
            raise ValueError("Invalid LD flags")
    heads = ld[ld.lead]
    pairs = ld.loc[ld.published_exact,["chrom","lead_pos37"]].drop_duplicates()
    if not (heads.pos37==heads.lead_pos37).all() or heads.duplicated(["chrom","pos37"]).any():
        raise ValueError("Ambiguous or invalid LD groups")
    block = heads[["chrom","pos37","pos38"]].rename(columns={"pos37":"lead_pos37","pos38":"lead_pos38"})
    x = ld.merge(block,how="left",validate="m:1",on=["chrom","lead_pos37"])
    if x.lead_pos38.isna().any():
        raise ValueError("Orphan LD group")
    write(x.drop(columns=["pos37","lead_pos37"]),dest/"LD_Sensitivity_GRCh38.tsv")
    return dict(LD="503 modern comparators, HQ SNVs, r2 > 0.05",
                LD_SNVS=len(ld), LD_leads=len(heads), LD_exact_leads=int(heads.published_exact.sum()),
                LD_groups_with_published_lead=len(pairs), LD_eligible_published=int(ld.published_exact.sum()))


def base_ax(ax,rs,frame):
    gene,_,_,_,base = MARKERS[rs]
    ax.set_title(f"{gene}    {rs} {base}",fontsize=10.7,loc="left",pad=9)
    ax.grid(axis="y",color="#E3E7EB",lw=.8)
    ax.set(xlim=(9,0),xticks=[8,6,4,2,0])
    g = frame[(frame.rsid==rs)&frame.bp.isin(CENTERS)].sort_values("bp")
    if len(g) and g.local_pct.notna().any():
        color=RED if g.scope.str.startswith("outside").any() else BLUE
        line = g.set_index("bp").reindex(CENTERS)
        ax.plot(line.index/1000,line.local_pct,marker="o",ms=4,lw=1.8,color=color,zorder=3)
    else:
        ax.text(.5,.5,"Unavailable",ha="center",transform=ax.transAxes)
    ax.set_ylim(bottom=0)
    return g


def plot_reich(fig3, y, dest, mode):
    tab = fig3.merge(y[["rsid","bp","n","AC","scope","local_pct"]],on=["rsid","bp"],how="left",validate="1:1")
    tab["abs_error_pp"]=(tab.local_pct-tab.figure3_approx_pct).abs()
    write(tab,dest/"Fig3_windows.tsv")
    by = tab.groupby("rsid",sort=False).agg(scope=("scope","first"),windows=("abs_error_pp","count"),
                       mae_pp=("abs_error_pp","mean"), max_error_pp=("abs_error_pp","max")).reset_index()
    write(by,dest/"Fig3_error.tsv")
    fig,axes=plt.subplots(2,3,figsize=(12,6.7),sharex=True)
    for i,(rs,ax) in enumerate(zip(REICH,axes.flat)):
        g=tab[tab.rsid==rs]
        ax.plot(g.bp/1000,g.figure3_approx_pct,"--",color="#757E85",lw=1.35,marker="x",ms=5)
        base_ax(ax,rs,tab)
        if not i%3:
            ax.set_ylabel("Allele frequency (%)")
        if i>=3:
            ax.set_xlabel("Thousand years before present")
    fig.subplots_adjust(top=.82,bottom=.14,left=.07,right=.98,hspace=.39,wspace=.25)
    fig.text(.07,.945,"Six ancient allele trajectories",fontsize=17,weight="bold")
    fig.text(.07,.893,"HQ panel",color=BLUE,weight="bold")
    fig.text(.19,.893,"Outside HQ  ·  diagnostic only",color=RED,weight="bold")
    fig.text(.475,.893,"Dashed line   Published curve (approx.)",color="#535E69")
    fig.text(.07,.024,f"Akbari et al. 2026   /   Fig. 3a–f      •      {mode.replace('_',' ')}      •      Each point pools a 1,000-year interval.",fontsize=9)
    save(fig,dest/"Fig3_Trajectories")
    return dict(fig3_evaluable=int(tab.local_pct.count()),fig3_MAE_pp=tab.abs_error_pp.mean(),
                fig3_max_error_pp=tab.abs_error_pp.max())


def describe_change(y, rs, old, new):
    g=y[y.rsid==rs].set_index("bp")
    row=dict(rsid=rs,counted=MARKERS[rs][-1],older_bp=old,newer_bp=new)
    if old not in g.index or new not in g.index:
        return dict(row,scope="unavailable")
    a,b=g.loc[old],g.loc[new]
    return dict(row,scope=a.scope,n_old=a.n,n_new=b.n,older_pct=a.local_pct,
                newer_pct=b.local_pct,delta_pp=b.local_pct-a.local_pct)


def study2024(y, ld, extra, a, dest):
    primary=["rs3135388","rs4988235","rs174576"]
    add=[rs for rs in OTHER if rs not in primary and rs in set(y.rsid)]
    z=y[y.rsid.isin(primary+add) & y.bp.isin(CENTERS)].copy()
    z["counted"] = z.rsid.map({k:v[-1] for k,v in MARKERS.items()})
    write(z,dest/"TimeSeries.tsv")
    fig,axes=plt.subplots(1,3,figsize=(12.2,3.95))
    for i,(rs,ax) in enumerate(zip(primary,axes)):
        base_ax(ax,rs,z)
        ax.set_xlabel("Thousand years before present")
        if i==0:
            ax.axvspan(0,2,color=RED,alpha=.07)
            ax.set_ylabel("Allele frequency (%)")
    fig.subplots_adjust(left=.07,right=.98,bottom=.25,top=.74,wspace=.26)
    fig.text(.07,.91,"MS susceptibility and dietary adaptation",fontsize=16,weight="bold")
    fig.text(.07,.035,"Ancient West Eurasia    /    Orange marks a non-HQ diagnostic. Shading marks the last 2,000 years. FADS uses one regional marker.",fontsize=9)
    save(fig,dest/"MS_LCT_FADS")
    changes=[describe_change(z,rs,u,v) for rs,u,v in [
        ("rs3135388",6500,2500),("rs3135388",2500,500),
        ("rs4988235",5500,500),("rs174576",7500,500)]]
    write(changes,dest/"TimeContrasts.tsv")
    if ld is not None:
        # Do not infer allele orientation from a gene, rsID or frequency.
        xrows=[]
        for rs in OTHER:
            gene,c,pos,r,b=OTHER[rs]
            s=ld[(ld.chrom=="chr"+str(c)) & (ld.pos38==pos)]
            if len(s)!=1:
                continue
            v=s.iloc[0]
            if {v.REF,v.ALT}!={r,b}:
                continue
            expected=-1 if rs=="rs7747253" else 1
            val=v.X*(1 if v.ALT==b else -1)
            xrows.append(dict(rsid=rs,gene=gene,chrom=c,pos38=pos,counted=b,X_for_counted=val,
                       direction_2024="down" if expected<0 else "up",same_direction=(expected*val>0)))
        if xrows:
            write(xrows,dest/"CrossPaper_X.tsv")
    if extra is not None and len(extra[1]):
        region=check_counts(extra[1])
        region["display_pct"]=region.local_pct.where(region.n>=30)
        write(region,dest/"MS_Regions.tsv")
    if a.ars:
        ars_plot(a.ars,dest)
    return dict(available_trajectories=z.loc[z.n>0,"rsid"].nunique(),
                ARS="published_table_redraw" if a.ars else "requires_ancestry_scores",
                ancestry_specific_selection="not_estimated",
                T2DM_incidence="not_estimated")


def ars_plot(path,dest):
    """Optional published mean/std import following ekirving/mesoneo_paper scripts/ars_plot.R."""
    d=pd.read_csv(path,sep=None,engine="python")
    d=d[["phenotype","ancestry","mean","std"]].copy()
    d["phenotype"]=d.phenotype.astype(str).str.split("/").str[-1].str.split(".gwas.",regex=False).str[0]
    d["ancestry"]=d.ancestry.replace({"Farmer":"Neolithic farmer","Yamnaya":"Steppe"})
    ancestries=["WHG","EHG","CHG","Neolithic farmer","Steppe"]
    if d.duplicated(["phenotype","ancestry"]).any() or not np.isfinite(d[["mean","std"]]).all().all() or (d["std"]<0).any():
        raise ValueError("Invalid ancestry score table")
    names=sorted(d.phenotype.unique())
    if not names or any(set(v.ancestry)!=set(ancestries) for _,v in d.groupby("phenotype")):
        raise ValueError("Expected exactly five ancestries per phenotype")
    fig,ax=plt.subplots(figsize=(10,2.2+.48*len(names)))
    for i,name in enumerate(ancestries):
        g=d[d.ancestry==name].set_index("phenotype").loc[names]
        ax.errorbar(g["mean"],np.arange(len(names))+.15*(i-2),xerr=1.96*g["std"],fmt="o",ms=3,label=name,lw=1)
    ax.axvline(0,lw=1,color="0.7")
    ax.set(yticks=range(len(names)),yticklabels=names,xlabel="Ancestral risk score (z)")
    ax.legend(ncol=3,loc="lower center",bbox_to_anchor=(.5,1.02),frameon=False)
    save(fig,dest/"Fig5_ARS")
    write(d,dest/"Fig5_ARS.tsv")


def analysis(a,tmp):
    need_reich=a.action in ("run","reich")
    ref,wref,fref=references()
    if a.source_data:
        series,w,leads,counts,ld,extra=archived(a,ref,wref,fref)
    else:
        series,w,leads,counts,ld,extra=from_pgen(a,tmp,ref,need_reich)
    y=check_counts(series)
    if y.duplicated(["rsid","bp"]).any():
        raise ValueError("Duplicate measurement")
    for module in (["reich","willerslev"] if a.action=="run" else [a.action]):
        dest=tmp/module
        dest.mkdir()
        if extra is not None:
            write(extra[0],dest/"MarkerQC.tsv")
        metrics=dict(mode=a.mode)
        if module=="reich":
            metrics.update(audit_leads(w,leads,ref,wref,dest))
            metrics.update(plot_reich(fref,y,dest,a.mode))
            metrics.update(ld_check(ld,dest))
            metrics["selection_GLMM"]="not_refitted"
            write([counts],dest/"Panel.tsv")
            expected=dict(ancient=13936,modern=503,n_psam=16339,HQ_autosomal_rows=9739624,
                          HQ_biallelic_SNVs=8074573,n_pvar=52382872)
            write([dict(item=k,expected=n,observed=counts.get(k),status=(
                "missing" if k not in counts else "match" if counts[k]==n else "review"))
                   for k,n in expected.items()],dest/"PanelChecks.tsv")
        else:
            metrics.update(study2024(y,ld,extra,a,dest))
        write([metrics],dest/"Summary.tsv")
        print(module,metrics,flush=True)


def publish(tmp,root,mod,a):
    folder=tmp/mod
    target=root/mod
    if target.is_symlink() or (target.exists() and not (target/"replication.json").is_file() and any(target.iterdir())):
        raise ValueError(f"Output is not owned by this workflow: {target}")
    files={k:dict(path=p.name if a.source_data else str(p),size=p.stat().st_size,mtime_ns=p.stat().st_mtime_ns)
           for k,p in inputs(a) if p.is_file() and (k.startswith("SDS")== (mod=="sds"))}
    (folder/"replication.json").write_text(json.dumps(dict(module=mod,inputs=files),indent=2)+"\n")
    backup=tmp/("prior_"+mod)
    if target.exists():
        target.rename(backup)
    try:
        folder.rename(target)
    except BaseException:
        if backup.exists():
            backup.rename(target)
        raise


def main():
    a=options()
    if a.action=="check":
        describe(a)
        return 0
    global pd,np,plt
    import pandas as pd
    import numpy as np
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt
    plt.rcParams.update({"axes.spines.right":False,"axes.spines.top":False,"axes.edgecolor":"#A9B4BC",
                         "axes.titleweight":"bold","font.size":10,"text.color":DARK,"pdf.fonttype":42})
    a.out.mkdir(exist_ok=True,parents=True)
    errors=[]
    with tempfile.TemporaryDirectory(prefix=".work-",dir=a.out) as td:
        tmp=Path(td)
        if a.action in ("run","reich","willerslev"):
            try:
                analysis(a,tmp)
            except Exception:
                errors.append("ancient")
                traceback.print_exc()
        if a.action in ("run","sds"):
            try:
                import replicate_sds as sds
                dest=tmp/"sds"
                dest.mkdir()
                result=sds.example(CFG,dest,save,write)
                if a.sds_file.is_file():
                    result.update(sds.uk10k(a.sds_file,dest,save,write))
                    result["UK10K"]="release_reanalysis"
                elif a.sds_required:
                    raise FileNotFoundError(a.sds_file)
                else:
                    result["UK10K"]="missing_release"
                write([result],dest/"Summary.tsv")
                print("sds",result,flush=True)
            except Exception:
                errors.append("sds")
                traceback.print_exc()
        with contextlib.closing(DirectoryLock(a.out)) as lock:
            for mod in MODULES:
                if (tmp/mod/"Summary.tsv").exists() and not (mod!="sds" and "ancient" in errors):
                    publish(tmp,a.out,mod,a)
    if errors:
        print("No new results for failed modules. Check logs.",errors,file=sys.stderr)
        return 1
    return 0


class DirectoryLock:
    def __init__(self,path):
        self.fd=os.open(path,os.O_RDONLY)
        fcntl.flock(self.fd,fcntl.LOCK_EX)
    def close(self):
        os.close(self.fd)


if __name__=="__main__":
    sys.exit(main())
