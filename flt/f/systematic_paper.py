"""Build the figures and workbooks from a single completed run."""
import csv
import json
import os
import sys
import subprocess
import textwrap
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np
import pandas as pd
from openpyxl import Workbook
from openpyxl.cell import WriteOnlyCell
from openpyxl.styles import Font, PatternFill
from openpyxl.utils import get_column_letter

ROOT=Path(os.environ["FLT_OUT"])
DEST=Path(os.environ["FLT_PAPER"])
PANEL=os.environ["FLT_PANEL"]
DARK,TEAL,RED,GRAY="#21394a","#007d78","#bd4e3d","#81939d"
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":9,"axes.spines.top":False,
                     "axes.spines.right":False,"axes.labelcolor":DARK,"axes.titlecolor":DARK,
                     "pdf.fonttype":42,"savefig.facecolor":"white"})

def read(path):
    if not path.is_file() or not path.stat().st_size:
        return pd.DataFrame()
    try:
        return pd.read_csv(path,sep="\t" if path.suffix in {".tsv",".txt"} else ",",low_memory=False)
    except pd.errors.EmptyDataError:
        return pd.DataFrame()

def manifest():
    data=read(ROOT/"screen/pairs.tsv")
    if data.empty or data.duplicated(["food","outcome"]).any():
        raise ValueError("Missing or duplicated planned pairs")
    return data

def folder(r):
    return ROOT/"followup"/r.outcome/r.food

def design(title,sub,shape=(2,2),size=(13,9)):
    fig,axes=plt.subplots(*shape,figsize=size,layout="constrained",squeeze=False)
    fig.suptitle(title+"\n"+sub,fontsize=15,fontweight="semibold",color=DARK,ha="left",x=.02)
    return fig,axes.ravel()

def save(pdf,fig):
    pdf.savefig(fig)
    plt.close(fig)

def empty(ax,reason):
    ax.set_axis_off()
    ax.text(.04,.55,textwrap.fill(reason,64),transform=ax.transAxes,color=GRAY,va="center")

def logp(p):
    return -np.log10(np.clip(pd.to_numeric(p,errors="coerce"),1e-300,1))

def bars(ax,df,label,value,title,axis,limit=12,score=None):
    ax.set_title(title,loc="left",fontsize=11,fontweight="bold")
    if not {label,value}.issubset(df):
        return empty(ax,"No estimates available for this analysis.")
    d=df.dropna(subset=[label,value]).copy()
    # Header-only enrichment tables have object dtype but are valid empty results.
    if d.empty: return empty(ax,"No estimable results for this analysis.")
    d[value]=pd.to_numeric(d[value],errors="raise").astype(float)
    d=d[np.isfinite(d[value])]
    if d.empty: return empty(ax,"No estimable results for this analysis.")
    d["_rank"]=pd.to_numeric(d[score],errors="raise") if score else d[value].abs()
    d=d.sort_values("_rank",ascending=bool(score)).head(limit).iloc[::-1]
    colors=[TEAL if x>=0 else RED for x in d[value]]
    ax.barh(range(len(d)),d[value],color=colors,height=.61)
    ax.set_yticks(range(len(d)),[textwrap.fill(str(x).replace("_"," "),36) for x in d[label]],fontsize=7)
    ax.axvline(0,color=GRAY,lw=.6); ax.set_xlabel(axis); ax.grid(axis="x",alpha=.13)

def scat(ax,d,x,y,title,xlab,ylab,color=None):
    ax.set_title(title,loc="left",fontsize=11,fontweight="bold")
    if not {x,y}.issubset(d): return empty(ax,"No fitted comparisons.")
    a=d.replace([np.inf,-np.inf],np.nan).dropna(subset=[x,y])
    if a.empty: return empty(ax,"No pair has both estimates.")
    cols=np.where(a[color].fillna(False),RED,TEAL) if color else TEAL
    ax.scatter(a[x],a[y],s=15,color=cols,alpha=.65,lw=0)
    ax.axhline(0,color=GRAY,lw=.6);ax.axvline(0,color=GRAY,lw=.6)
    ax.set(xlabel=xlab,ylabel=ylab)

def coverage(ax,d):
    stats=pd.DataFrame({k:d[k].notna().groupby(d.outcome_label).sum() for k in ["cox_p","forward_p","reverse_p","rg_p"]})
    stats.columns=["Cox","Forward MR","Reverse MR","LDSC"]
    stats.plot.barh(ax=ax,color=[GRAY,"#527aaf",TEAL,RED],width=.8)
    ax.set(xlabel="Pairs with estimates",ylabel="",title="Coverage across endpoints")
    ax.legend(frameon=False,fontsize=7,ncols=2)

def overview(pdf,d,title,reason=""):
    fig,ax=design(title,reason or "All planned pairs · effect estimates and model coverage")
    coverage(ax[0],d)
    scat(ax[1],d,"forward_b","rg","Forward MR and genetic correlation","IVW coefficient","LDSC rg","genetic_selected")
    scat(ax[2],d,"reverse_b","rg","Reverse MR and genetic correlation","IVW coefficient","LDSC rg","genetic_selected")
    sel=d.groupby("outcome_label",as_index=False).agg(n=("genetic_selected","sum"))
    bars(ax[3],sel,"outcome_label","n","Genetic follow-up","Selected pairs")
    save(pdf,fig)

def displayed(d,flag):
    selected=d[d[flag]].sort_values(["outcome","food"])
    limit=int(os.getenv("FLT_PAPER_LIMIT","3"))
    if limit:
        selected=selected.copy()
        both=pd.Series(np.inf,index=selected.index)
        clinical=selected.get("clinical_rank",both).fillna(np.inf) if flag=="cohort_selected" else both
        selected["display_rank"]=np.minimum(clinical,selected.get("genetic_rank",both).fillna(np.inf))
        selected=selected.sort_values(["outcome","display_rank","food"]).groupby("outcome",sort=False).head(limit)
    return selected

def pairs(pdf,d,flag,title,fn):
    selected=displayed(d,flag)
    if selected.empty: return overview(pdf,d,title,"No pair met this follow-up rule · full screening results")
    for r in selected.itertuples():
        fn(pdf,r,folder(r))

def genetic_map(pdf,d,title,columns):
    for y,g in d.groupby("outcome",sort=False):
        g=g.sort_values(["category","food_label"])
        for lo in range(0,len(g),45):
            h=g.iloc[lo:lo+45]
            fig,ax=plt.subplots(figsize=(9,max(5,len(h)*.21+2)),layout="constrained")
            vals=h[[stem+"_p" for stem in columns]].apply(logp).to_numpy(float)
            shown=np.ma.masked_invalid(vals)
            cmap=plt.get_cmap("viridis").copy();cmap.set_bad("#e4e9eb")
            im=ax.imshow(shown,aspect="auto",cmap=cmap,vmin=0,vmax=max(3,np.nanmax(vals) if np.isfinite(vals).any() else 3))
            ax.set_xticks(range(len(columns)),columns);ax.set_yticks(range(len(h)),h.food_label,fontsize=7)
            ax.set_title(title+" · "+str(h.outcome_label.iloc[0]),loc="left")
            fig.colorbar(im,ax=ax,label="−log₁₀ P   ·   gray = unavailable")
            save(pdf,fig)

def mr_pages(pdf,d):
    for oid,g in d.groupby("outcome",sort=False):
        fig,a=design("Bidirectional Mendelian randomization",str(g.outcome_label.iloc[0])+" · signed effects in the GWAS outcome units")
        for i,side in enumerate(["forward","reverse"]):
            bars(a[i],g,"food_label",side+"_b",side.capitalize()+" IVW, lowest P values","IVW coefficient",score=side+"_p")
        scat(a[2],g,"forward_b","mv_b","Univariable and adjusted MR","Forward IVW","Multivariable IVW","clinical_selected")
        bars(a[3],g,"food_label","rg","Genome-wide sharing, lowest P values","Genetic correlation",score="rg_p")
        save(pdf,fig)

def cohort_page(pdf,r,f):
    fig,a=design("Food liking, intake and phenotype",f"{r.food_label} × {r.outcome_label} · {r.basis}")
    z=read(f/"01intake/spearman_selected_actual_liking.csv")
    label=next((x for x in ["actual_intake","intake","intake_group","intake_field","food_consumption_group"] if x in z),"intake_group")
    bars(a[0],z,label,"cor","WebQ food groups","Spearman correlation",16,score="p")
    z=read(f/"01lm/lm_results.csv")
    bars(a[1],z,"trait","beta","Behavioural and physical phenotypes","Coefficient in outcome units",score="p")
    grid=read(f/"01cox/residential-grids.csv")
    a[2].set_title("Residential mean liking · 10 km cells",loc="left")
    if {"km","avg"}.issubset(grid):
        g=grid[(grid.km==10)&grid.avg.notna()]
        outline=read(Path(os.environ["FLT_CONFIG"])/"britain-outline.tsv")
        for _,ring in outline.groupby("ring"): a[2].plot(ring.east,ring.north,color="#bac7c8",lw=.35)
        if len(g):
            im=a[2].scatter(g.east,g.north,c=g.avg,s=5,marker="s",cmap="viridis");fig.colorbar(im,ax=a[2],label="Mean rating")
        a[2].set_aspect("equal");a[2].axis("off")
    else: empty(a[2],"No residential estimates available.")
    g=read(f/"01cox/focal-subgroups.csv")
    if "HR" in g:
        g["stratum"]=g.model+" "+g.level.fillna("").astype(str);g["logHR"]=np.log(g.HR)
    bars(a[3],g,"stratum","logHR","Incident outcome sensitivity","Log hazard ratio")
    save(pdf,fig)

def molecular(pdf,r,f):
    fig,a=design("Plasma proteins and brain MRI",f"{r.food_label} × {r.outcome_label}")
    lim=read(f/"01protein/limma/all_limma_results.csv")
    for i,arm in enumerate(("liking","intake")):
        z=lim[lim.analysis.eq(arm)].copy() if "analysis" in lim else lim
        if "P.Value" in z: z["logp"]=logp(z["P.Value"]);z["hit"]=z["adj.P.Val"]<.05
        scat(a[i],z,"effect","logp","Protein associations · "+arm,"High minus low","−log₁₀ P","hit")
    m=read(f/"01lm/mri/mri_lm_results.csv")
    if "field_id" in m:
        col=next((c for c in ["label","name","phenotype","region","field_id"] if c in m),"field_id")
        bars(a[2],m,col,"beta_standardized","MRI associations","Standardized beta",score="P")
    else: empty(a[2],"No MRI models were requested.")
    g=read(f/"01protein/cox"/r.food/"protein_cox_all.csv")
    if "HR" in g:g["logHR"]=np.log(g.HR)
    bars(a[3],g,"protein","logHR","Candidate protein–incident outcome","Log hazard ratio")
    save(pdf,fig)
    anatomy=Path(os.environ["FLT_PAPER_TMP"])/r.outcome/r.food/"anatomy"
    if not m.empty and ((m.family=="ThicknessDK") & (m.status=="ok")).any():
        script=Path(__file__).with_name("s1_5_mri_lm.plot.py")
        subprocess.run([sys.executable,str(script),"--results",str(f/"01lm/mri/mri_lm_results.csv"),
                        "--out",str(anatomy)],env={**os.environ,"FLT_OUT":str(f)},check=True)
    images=sorted(anatomy.rglob("*.png"))
    imgs=[i for i in images if i.name in {"a_thickness_FDR05.png","FA27.png","MD27.png"}]
    if imgs:
        fig,axes=design("Anatomical distribution of MRI associations",r.food_label,shape=(1,len(imgs)),size=(14,5))
        for ax,path in zip(axes,imgs):
            ax.imshow(plt.imread(path));ax.axis("off");ax.set_title(path.stem.replace("_"," "))
        save(pdf,fig)

def genetics(pdf,r,f):
    fig,a=design("Shared-variant and functional follow-up",f"{r.food_label} × {r.outcome_label}",shape=(3,2),size=(14,13))
    full=next((f/"03placo").glob("*_all.tsv.gz"),None)
    if full:
        # Retain the strongest association in every occupied 100-kb bin.
        blocks=[]
        for chunk in pd.read_csv(full,sep="\t",usecols=["CHR1","POS1","P_PLACO"],chunksize=400000):
            chunk["bin"]=chunk.POS1//100000
            blocks.append(chunk.groupby(["CHR1","bin"]).P_PLACO.min())
        g=pd.concat(blocks).groupby(level=[0,1]).min().reset_index()
        off=0; mids=[];chrom=[]
        for n,h in g.groupby("CHR1",sort=True):
            xx=h.bin-h.bin.min(); width=xx.max()+12
            a[0].scatter(xx+off,logp(h.P_PLACO),s=2,c=TEAL if int(n)%2 else "#778da6",rasterized=True)
            mids.append(off+xx.max()/2);chrom.append(n);off+=width
        a[0].set_xticks(mids,chrom,fontsize=6);a[0].axhline(5,color=RED,lw=.8,ls="--")
        a[0].set(title="PLACO+ genome scan",xlabel="Chromosome",ylabel="−log₁₀ P")
    else:empty(a[0],"Genome scan unavailable.")
    z=read(f/"03phewas/lead_phewas_results.tsv")
    if "canonical_trait" in z:z=z.groupby("canonical_trait").locus.nunique().rename("loci").reset_index()
    bars(a[1],z,"canonical_trait","loci","Lead-variant PheWAS","Distinct loci")
    z=read(f/"03annotation/enrichment/representatives.csv")
    bars(a[2],z,"Description","Enrichment","Candidate-gene enrichment","Fold enrichment",8,score="P")
    z=read(f/"03annotation/MAGMA_GTEx54_all.csv")
    bars(a[3],z,"name","BETA","MAGMA tissue expression","Gene-property beta",9,score="P")
    z=read(f/"03placo/coloc-results.csv")
    if not z.empty and "p12" in z:z=z[np.isclose(z.p12,1e-5,rtol=1e-5,atol=0)]
    bars(a[4],z,"lead","PP_H4","Regional colocalization","Posterior probability H4",8)
    z=read(f/"03placo/expression-coloc.csv")
    if not z.empty and "expression_sd" in z:
        z=z[(z.expression_sd==1)&np.isclose(z.get("p12",np.nan),1e-5)];z["test"]=z.gene+" · "+z.comparison
    bars(a[5],z,"test","PP_H4","Blood expression colocalization","Posterior probability H4",8)
    save(pdf,fig)
    tracks=read(f/"03placo/regional-tracks.csv")
    gene_files=list(f.glob("03annotation/gene_mapping/*gene_evidence.tsv"))
    evidence=read(gene_files[0]) if gene_files else pd.DataFrame()
    if not tracks.empty or not evidence.empty:
        fig,b=design("Regional association and gene evidence",r.food_label+" × "+r.outcome_label,shape=(2,2))
        expnames=list(tracks.track.unique()) if "track" in tracks else []
        for ax,key in zip(b[:3],[r.food,r.outcome,next((t for t in expnames if t not in (r.food,r.outcome)),None)]):
            if key not in expnames:
                empty(ax,"No expression track available at the selected region.");continue
            z=tracks[tracks.track==key]
            ax.scatter(z.POS/1e6,logp(z.P),s=5,c=TEAL,rasterized=True)
            ax.set(xlabel="Position in harmonized GWAS build (Mb)",ylabel="−log₁₀ P",title=key)
        bars(b[3],evidence,"Gene","Evidence_count","Mapped gene evidence","Number of supporting criteria")
        save(pdf,fig)

def append_sheet(book,name,columns,rows):
    ws=book.create_sheet(name)
    ws.freeze_panes="B2"
    for i,k in enumerate(columns,1):
        ws.column_dimensions[get_column_letter(i)].width=min(38,max(14,len(str(k))+3))
    header=[]
    for value in columns:
        cell=WriteOnlyCell(ws,value=str(value));cell.fill=PatternFill("solid",fgColor="245465")
        cell.font=Font(color="FFFFFF",bold=True);header.append(cell)
    ws.append(header)
    for row in rows: ws.append([None if pd.isna(v) else v for v in row])
    return ws

def tables(d):
    w=Workbook(write_only=True)
    selected = "cohort_selected" if (ROOT/"01cox/cox_results_table.csv").is_file() else "genetic_selected"
    show=displayed(d,selected).copy()
    if show.empty:
        show = d.copy()
    for stem in ("cox","forward","reverse","mv"):
        if stem+"_se" in show:
            show[stem+"_lower"]=show[stem+"_b"]-1.96*show[stem+"_se"]
            show[stem+"_upper"]=show[stem+"_b"]+1.96*show[stem+"_se"]
    cols=["food_label","outcome_label","basis","cox_n","cox_events"]
    for stem in ("cox","forward","reverse","mv"):
        cols.extend([stem+"_b",stem+"_lower",stem+"_upper",stem+"_p",stem+"_q"])
    cols.extend(["rg","rg_se","rg_p","rg_q","h2_precision","mv_strength","mv_min_conditional_F",
                 "ea2_b","ea2_se","ea2_p","ea2_q","ea2_n_iv","ea2_status","ea2_reverse_agrees"])
    cols=[col for col in cols if col in show]
    append_sheet(w,"Prioritized estimates",cols,show[cols].itertuples(index=False,name=None))
    z=read(ROOT/"01cox/participant-characteristics.csv")
    if not z.empty: append_sheet(w,"Participants",z.columns,z.itertuples(index=False,name=None))
    z=read(ROOT/"screen/coverage.tsv")
    append_sheet(w,"Screen coverage",z.columns,z.itertuples(index=False,name=None))
    reports = Path(os.environ["FLT_REPORTS"])
    qc = read(reports/"gwas-inputs.tsv")
    if not qc.empty:
        append_sheet(w,"GWAS inputs",qc.columns,qc.itertuples(index=False,name=None))
    if "ea2_q" in d:
        ea = d[d.ea2_status.notna()].sort_values(["outcome","ea2_q","food"])
        cols = ["outcome_label","food_label","reverse_b","reverse_q","rg","rg_q",
                "h2_precision","ea2_b","ea2_se","ea2_p","ea2_q","ea2_n_iv","ea2_status","ea2_reverse_agrees"]
        append_sheet(w,"Education discovery",cols,ea[cols].itertuples(index=False,name=None))
    w.save(DEST/"Table1.xlsx")
    w=Workbook(write_only=True); index=[]
    # Group results by scientific question across pairs. Keep full variant, probe
    # and annotation dumps indexed on disk so Excel remains usable.
    families=[
        ("S01 Full screen",["screen/pairs.tsv"]),
        ("S02 Prospective cohort",["01cox/cox_results_table.csv","01cox/cox-sensitivity.csv"]),
        ("S03 Cross-sectional",["cohort-associations/cross-sectional.csv"]),
        ("S04 Bidirectional MR",[f"02uvmr/{PANEL}/uvmr_results.csv",f"02uvmr/{PANEL}/covariates/uvmr_results.csv"]),
        ("S05 MR diagnostics",[f"02uvmr/{PANEL}/uvmr_sensitivity_table.csv",f"02uvmr/{PANEL}/uvmr_snp_counts.csv"]),
        ("S06 Adjusted MR",[f"02mvmr/{PANEL}/mvmr_all_results.csv",f"02mvmr/{PANEL}/*conditional*.csv"]),
        ("S07 Genetic correlation",[f"02ldsc/{PANEL}/ldsc_hdl_results.csv",f"02ldsc/{PANEL}/inputs/*.csv"]),
        ("S08 Cohort profiles",["followup/*/*/01intake/spearman_selected_actual_liking.csv","followup/*/*/01cox/focal-subgroups.csv","followup/*/*/01lm/lm_results.csv"]),
        ("S09 MRI",["followup/*/*/01lm/mri/mri_lm_results.csv"]),
        ("S10 Proteins",["followup/*/*/01protein/limma/shared_same_direction_proteins.csv","followup/*/*/01protein/linear/FLT_protein_linear_all.csv","followup/*/*/01protein/cox/*/protein_cox_all.csv"]),
        ("S11 Shared loci",["followup/*/*/03placo/*_summary.tsv","followup/*/*/03annotation/native/leadSNPs.txt","followup/*/*/03annotation/native/GenomicRiskLoci.txt"]),
        ("S12 Genes and tissue",["followup/*/*/03annotation/gene_mapping/*gene_evidence.tsv","followup/*/*/03annotation/native/eqtlgen-mapping.tsv","followup/*/*/04smr/matched.tsv","followup/*/*/03annotation/MAGMA_GTEx54_all.csv","followup/*/*/03annotation/enrichment/representatives.csv"]),
        ("S13 Colocalization",["followup/*/*/03placo/coloc-results.csv","followup/*/*/03placo/expression-coloc.csv","followup/*/*/03placo/credible-overlap.csv"]),
        ("S14 PheWAS",["followup/*/*/03phewas/trait_counts.tsv","followup/*/*/03phewas/source_coverage.tsv"]),
        ("S15 Sample overlap",["followup/*/*/overlap/overlap-mrlap.csv","education-discovery/*/discovery-ivw.csv","followup/*/*/overlap/independent-mr.csv"]),
        ("S16 Instruments",["instruments/*/*.tsv"]),
    ]
    from itertools import chain,islice
    included={}
    for label,patterns in families:
        paths=sorted(set(p for pat in patterns for p in ROOT.glob(pat) if p.is_file() and p.stat().st_size))
        columns=["source","pair_food","pair_outcome"]
        sources=[]
        for path in paths:
            sep="," if path.suffix==".csv" else "\t"
            with path.open(encoding="utf-8-sig",newline="") as fh:
                head=next(csv.reader(fh,delimiter=sep),[])
            if not head: continue
            rel=path.relative_to(ROOT); source=str(rel)
            included[source]=label
            context=(source,rel.parts[2],rel.parts[1]) if rel.parts[0]=="followup" else (source,None,None)
            sources.append((path,sep,context))
            columns.extend(x for x in head if x not in columns)
        def records():
            for path,sep,context in sources:
                for chunk in pd.read_csv(path,sep=sep,chunksize=25000,low_memory=False):
                    for key,value in zip(columns[:3],context):chunk[key]=value
                    yield from chunk.reindex(columns=columns).itertuples(index=False,name=None)
        it=records();n=0
        while True:
            first=next(it,None)
            if first is None:
                if n==0: append_sheet(w,label,columns,[])
                break
            name=label if n==0 else (label[:24]+" part"+str(n+1))
            append_sheet(w,name,columns,chain([first],islice(it,1048574)))
            n+=1
        index.append([label,len(sources),max(1,n)])
    file_rows=((str(path.relative_to(ROOT)),included.get(str(path.relative_to(ROOT))),path.stat().st_size)
               for path in sorted(ROOT.rglob("*")) if path.is_file() and path.suffix in {".tsv",".csv",".gz",".out",".txt"}
               and not any(part in {"logs","magma"} for part in path.relative_to(ROOT).parts))
    append_sheet(w,"File index",["Full table in this run","Workbook section","Bytes"],file_rows)
    scans=[]
    for path in sorted(ROOT.glob("followup/*/*/03placo/*_all.tsv.gz")):
        scans.append([path.parents[2].name,path.parents[1].name,str(path.relative_to(ROOT)),path.stat().st_size])
    append_sheet(w,"Genome scans",["Outcome","Food","Full variant table","Compressed bytes"],scans)
    statuses=[]
    for path in sorted(ROOT.glob("followup/*/pair-*.json")):
        record=json.loads(path.read_text())
        for pair in record["pairs"] or [{"food":None,"status":"no_selected_pair"}]:
            statuses.append([record["outcome"],path.stem,pair["food"],pair["status"]])
    append_sheet(w,"Follow-up status",["Outcome","Analysis","Food","Status"],statuses)
    append_sheet(w,"Contents",["Table","Source files","Sheets"],index)
    w.save(DEST/"Supplementary_Tables.xlsx")

def supplemental(pdf,d,i):
    titles=["Screen coverage","Cox sensitivity","Forward MR","Reverse MR","Instrument and direction diagnostics",
            "Genetic correlation","Clinical and genetic triangulation","Sample overlap and phenotype","Regional and gene evidence"]
    title=titles[i-1]
    if i==1:return overview(pdf,d,title)
    if i==8:
        cross=read(ROOT/"cohort-associations/cross-sectional.csv")
        audit=pd.concat([read(f) for f in ROOT.glob("followup/*/*/overlap/overlap-mrlap.csv")],ignore_index=True) if any(ROOT.glob("followup/*/*/overlap/overlap-mrlap.csv")) else pd.DataFrame()
        for y,g in d.groupby("outcome"):
            fig,a=design(title,str(g.outcome_label.iloc[0]))
            z=cross[(cross.outcome==y)&(cross.direction=="measure_to_liking")&(cross.model=="socioeconomic")] if not cross.empty else cross
            bars(a[0],z,"food","beta","Direct cohort association","Adjusted beta",score="p")
            scat(a[1],g,"rg","gcov_int","Cross-trait LDSC intercept","Genetic correlation","Intercept")
            z=audit[audit.gwas_id.isin(g.food)] if "gwas_id" in audit else audit
            # Use the actual outcome identifier in either MRlap direction.
            if not z.empty:
                key=[c for c in ["exposure","outcome","exposure_id","outcome_id"] if c in z]
                if key:z=z[z[key].eq(y).any(axis=1)]
            scat(a[2],z,"observed_effect","corrected_effect","MRlap sensitivity","Observed IVW","Corrected effect")
            idata=read_independent(y)
            bars(a[3],idata,"gwas_id","beta","Independent discovery instruments","IVW beta",score="p")
            save(pdf,fig)
        return
    for y,g in d.groupby("outcome"):
        fig,a=design(title,str(g.outcome_label.iloc[0]),shape=(1,2),size=(13,6))
        if i==2:
            bars(a[0],g,"food_label","cox_b","Primary prospective model","Log HR",score="cox_p")
            z=read(ROOT/"01cox/cox-sensitivity.csv")
            if not z.empty:z=z[z.outcome.isin(g.cohort.dropna().unique())].copy();z["test"]=z["name"]+" · "+z.model
            bars(a[1],z,"test","beta","Complete case, landmark and recruitment origin","Log HR",score="P")
        elif i in (3,4):
            side="forward" if i==3 else "reverse"
            bars(a[0],g,"food_label",side+"_b","Primary IVW","Coefficient",score=side+"_p")
            z=read(ROOT/"02uvmr"/PANEL/"uvmr_results.csv")
            if not z.empty:z=z[(z.direction==side)&(z["outcome" if i==3 else "exposure"]==y)].copy();z["test"]=z["exposure" if i==3 else "outcome"]+" · "+z.method_id
            bars(a[1],z,"test","b","Across estimators, lowest P values","Method coefficient",score="pval")
        elif i==5:
            scat(a[0],g,"forward_nsnp","forward_Fmin","FLT instruments","Number of instruments","Minimum F")
            scat(a[1],g,"reverse_nsnp","reverse_Fmin","Outcome instruments","Number of instruments","Minimum F")
        elif i==6:
            bars(a[0],g,"food_label","rg","LDSC estimate","Genetic correlation",score="rg_p")
            z=read(ROOT/"02ldsc"/PANEL/"ldsc_hdl_results.csv")
            if not z.empty:z=z[(z.trait2==y)&(z.method=="hdl")]
            bars(a[1],z,"trait1","rg","HDL sensitivity after nominal LDSC","Genetic correlation",score="rg_p")
        elif i==7:
            scat(a[0],g,"cox_b","forward_b","Cohort and genetic effects","Cox log HR","Forward IVW","clinical_selected")
            scat(a[1],g,"mv_b","rg","Adjusted MR and shared genetics","MVMR coefficient","LDSC rg","genetic_selected")
        else:
            paths=[folder(r) for r in g[g.genetic_selected].itertuples()]
            ev=[read(f) for path in paths for f in path.glob("03annotation/gene_mapping/*gene_evidence.tsv")]
            g2=pd.concat(ev,ignore_index=True) if ev else pd.DataFrame()
            bars(a[0],g2,"Gene","Evidence_count","Mapped genes","Supporting criteria")
            ev=[read(f) for path in paths for f in path.glob("03placo/credible-overlap.csv")]
            g2=pd.concat(ev,ignore_index=True) if ev else pd.DataFrame()
            bars(a[1],g2,"gene","shared_in_all_three","Credible-set overlap","Variants in all three sets")
        save(pdf,fig)

def read_independent(outcome):
    return read(ROOT/"education-discovery"/outcome/"discovery-ivw.csv")

def main(stage):
    data=manifest()
    if stage=="tables":return tables(data)
    if stage=="supplement":
        for i in range(1,10):
            with PdfPages(DEST/f"FigS{i}.pdf") as pdf:supplemental(pdf,data,i)
        return
    with PdfPages(DEST/(stage.capitalize()+".pdf")) as pdf:
        if stage=="fig1":overview(pdf,data,"Genome-wide screen")
        elif stage=="fig2":mr_pages(pdf,data)
        elif stage=="fig3":pairs(pdf,data,"cohort_selected","Cohort profiles",cohort_page) if (ROOT/"01cox").exists() else genetic_map(pdf,data,"Evidence across estimators",["forward","reverse","mv"])
        elif stage=="fig4":pairs(pdf,data,"cohort_selected","Molecular profiles",molecular) if (ROOT/"01cox").exists() else supplemental(pdf,data,6)
        elif stage=="fig5":pairs(pdf,data,"genetic_selected","Shared genetic variation",genetics)
        else:raise ValueError(stage)

if __name__=="__main__":
    main(sys.argv[1])
