"""Fill editable manuscript and abstract files from the current study tables."""
from pathlib import Path
import re
from xml.sax.saxutils import escape
from zipfile import ZipFile, ZIP_DEFLATED

import numpy as np
import pandas as pd
from ehj_cross import CAD,TRAITS,NAMES

EXTRA={
 "GraphicalAbstract":dict(title="Baseline metabolic history and prediction error among matched twins",
    legend="a, CAD history classification in held-out first-year cases, with and without first-year MI, using the full-anchor score. Whiskers are family-bootstrap 95% intervals. b, CAD Brier error at low and high matched twin count in the common six-outcome cohort. Results are shown for the entire count group and for participants who subsequently developed CAD.",tables=["history_subgroups","common_gradient","common_population"]),
 "Fig6":dict(title="Coronary overlap, history specificity and matched twin support across outcomes",
    legend="a, The denominator is all first-year hospital cases of each related outcome. The bars separate identical CAD and outcome record dates from two different first-year dates. b, Full-anchor MI scores in held-out first-year MI cases, by strictly prior MI REF or no prior MI record with and without baseline CAD REF. Points and lines give medians and interquartile ranges. c, Full-anchor discrimination of prior CAD or AF in all classifiable cases and after the indicated exclusion. Counts give prior-history and comparison cases. Whiskers are family-bootstrap 95% intervals. d, One low and one high CAD-derived matched twin count group are evaluated in the same complete participants with known ten-year status for all six outcomes. Each contrast uses endpoint-specific risk deciles and censoring weights. Inner and outer intervals are pointwise and simultaneous family-bootstrap 95% intervals.",tables=["dates","date_overlap","history_profiles","history_subgroups","common_contrast","common_population","common_gradient","count_concordance"]),
 "Figs16":dict(title="Which case–comparison pairs contribute to history discrimination?",
    legend="The first-year MI (a) and AF (b) analyses are partitioned by baseline CAD REF status in the history-positive case and in the history-negative comparator. Each point gives the fraction of these pairs ranked concordantly, with half credit for ties. The numbers on the left give the two group sizes and the fraction of all pairs. The weighted mean of the cell AUCs equals the overall empirical AUC. Repeated pairs share individuals. Whiskers resample whole families and are shown only for cells with at least five families on each side. The workbook reports all five secondary endpoints.",tables=["history_pairs","history_profiles","endpoint_estimates"]),
 "Figs13":dict(title="Case frequency and prediction error in the same twin-count groups",
    legend="The same two groups of participants are compared for each target outcome. Counts were fixed using CAD development data. Each endpoint uses its own model and censoring weights. Panels show ten-year event frequency (a), overall Brier score (b), mean squared error among future cases (c), and mean squared error among noncases (d). The latter two panels have different horizontal scales.",tables=["common_gradient","common_population","common_contrast","count_concordance"]),
 "Figs14":dict(title="Cross-outcome ranking by six frozen ten-year risk models",
    legend="a, Rows give the outcome and columns give the model used to rank participants. All cells use the same participants eligible with known ten-year status for all six analyses. b, The paired AUC difference compares the endpoint-specific ranking with the CAD model ranking for that endpoint. Whiskers are family-clustered Bonferroni 95% simultaneous intervals across five contrasts. Workbook sheets also give IPCW average precision, the weighted event rate and a complete-profile sensitivity analysis. These values evaluate rankings. A CAD probability cannot be read as an absolute risk of another disease.",tables=["risk_matrix","paired_rank","common_population"]),
 "Figs15":dict(title="History classification and protein-model screening across outcomes",
    legend="a, Paired change in AUC after adding the frozen metabolic score to age, sex and lipid treatment for classifying the recorded history of first-year cases. NE indicates that the estimate was unavailable. b, Paired change in ten-year clinical plus protein AUC on the common REF-eligible test sample after metabolic screening beyond REF. Each label gives the additional number of training exclusions. Whiskers are pointwise family-bootstrap 95% intervals conditional on the training sample. The workbook includes matched random removals and the all-ICD test set.",tables=["history_increment","paired_screens","screen_counts"])
}
TITLE="Baseline metabolomic profiles distinguish prevalent from incident coronary artery disease"


def save_word(template,target,fields):
    """The template uses one XML text run per token. Preserve native formatting and references."""
    with ZipFile(template) as src,ZipFile(target,"w",ZIP_DEFLATED) as out:
        for key in src.namelist():
            data=src.read(key)
            if key=="word/document.xml":
                text=data.decode()
                text=re.sub(r"\{\{(\w+)\}\}",lambda m:escape(str(fields[m[1]])),text)
                data=text.encode()
            out.writestr(key,data)


def make_article(stage,tabs,cad,legends,full_cad=None):
    def one(table,**conditions):
        v=table
        for name,value in conditions.items():v=v[v[name]==value]
        if len(v)!=1:raise ValueError(f"Expected one row for {conditions}, found {len(v)}")
        return v.iloc[0]
    def ci(x):return f"{x.auc:.3f} (95% CI {x.lower:.3f}–{x.upper:.3f})"
    def native(x):return f"{x.auc:.3f} (95% CI {x.auc_lo:.3f}–{x.auc_hi:.3f})"
    dates=tabs["dates"].set_index("trait");c=dates.loc[CAD];m=dates.loc["mi"];hf=dates.loc["cvd_hfail"]
    ep=tabs["endpoint_estimates"].set_index("trait");cs=ep.loc[CAD]
    sub=tabs["history_subgroups"];no_mi=one(sub,trait=CAD,stratum="Without first-year counterpart")
    no_cad=one(sub,trait="cvd_afib",stratum="Baseline CAD REF negative")
    mi=tabs["history_profiles"].query('trait=="mi"').set_index("history")
    mp,mc,mn=[mi.loc[s] for s in ["Prior target REF","No prior target record, CAD REF positive","No prior target record, CAD REF negative"]]
    hf_native=ep.loc["cvd_hfail"];hf_common=one(tabs["common_contrast"],trait="cvd_hfail")
    cp=tabs["common_population"].iloc[0];cc=tabs["common_contrast"]
    grid=tabs["common_gradient"];wide=grid.pivot(index="trait",columns="group",values=["Brier","case_Brier","observed"])
    lower=int((wide.Brier.High<wide.Brier.Low).sum());worse=int((wide.case_Brier.High>wide.case_Brier.Low).sum())
    crosszero=int(((cc.sim_lower<=0)&(cc.sim_upper>=0)).sum())
    counts=grid[grid.trait==CAD].set_index("group");cor=tabs["count_concordance"].query('trait!="cvd_cad"').spearman_CAD_count
    hinc=tabs["history_increment"];inc=one(hinc,trait=CAD,metric="AUC");afinc=one(hinc,trait="cvd_afib",metric="AUC")
    treatment=one(cad["conditional_auc"],contrast="Within treatment")
    flags=one(cad["threshold_cells"],treatment="All",flag=1)
    feat=cad["volcano"].set_index("feature");sc=tabs["screen_counts"]
    base=one(sc,trait=CAD,arm="ICD only");scr=one(sc,trait=CAD,arm="REF + metabolic screen")
    perf=cad["lasso_performance"]
    def val(k,test,arm):return one(perf,metric=k,test_set=test,arm=arm).estimate
    full="All ICD eligible";ref="REF baseline eligible";old="ICD only";new="REF + metabolic screen"
    stroke=one(tabs["paired_screens"],trait="stroke_i",test_set=ref,arm=new,reference="REF screen",metric="AUC")
    scstroke=one(sc,trait="stroke_i",arm=new)
    g=cad["density_gradient"].query('layer=="met" and level>=0').sort_values("level");lo,hi=g.iloc[0],g.iloc[-1]
    count=one(cad["density_contrast"],layer="met"); err=cad["loss_forecast_test"].iloc[0]
    pair=tabs["paired_rank"].query('population=="Common known"').set_index("outcome")
    pa,pmi=pair.loc["cvd_afib"],pair.loc["mi"]
    mult=tabs["multiplicity"];unique=int(mult.loc[mult.n_endpoints>0,"participants"].sum())
    repeated=int(mult.loc[mult.n_endpoints>1,"participants"].sum())
    cells=tabs["history_pairs"]
    shared=one(cells,trait="mi",case_CAD=1,control_CAD=1); different=one(cells,trait="mi",case_CAD=1,control_CAD=0)
    dates_text=f"Among {c.first_year:,} first-year CAD cases, {c.target_prior:,} ({100*c.target_prior/c.first_year:.1f}%) had a UK Biobank first-occurrence record for CAD on or before enrollment."
    extent=lambda n:"all six" if n==6 else f"{n} of six"
    f={}
    f["abstract_background"]="A first hospital diagnosis can follow earlier recognition of coronary artery disease (CAD). We examined whether baseline metabolites identify this history and whether the number of similar reference participants predicts the accuracy of ten-year risk estimates."
    f["abstract_methods"]="We linked six cardiovascular outcomes by participant in UK Biobank. Disease-specific metabolic scores were developed in temporally separated cases and evaluated in first-year cases from held-out families. A common CAD-derived matched twin count defined subgroups for six risk models."
    f["abstract_results"]=(f"{dates_text} The history score distinguished {cs.positive:.0f} cases with prior records from {cs.negative:.0f} comparison cases (AUC {cs.auc:.3f}, 95% CI {cs.auc_lo:.3f}–{cs.auc_hi:.3f}). After excluding first-year myocardial infarction (MI), AUC was {ci(no_mi)}. "
        f"Adding metabolites to age, sex and lipid treatment increased AUC from {inc.reference_value:.3f} to {inc.model_value:.3f}. Of {different.total_pairs:,.0f} pairs used to distinguish prior MI, {100*different.share:.1f}% also differed in prior CAD status. "
        f"Among {cp.complete_known_all:,} common test participants with complete matching profiles, high twin count corresponded to lower average error for {extent(lower)} outcomes and higher error among eventual cases for {extent(worse)}.")
    f["abstract_conclusions"]="Baseline metabolites identified prior recorded CAD even after first-year MI was excluded. Broader coronary history contributed to the apparent discrimination of prior MI. Matched twin counts characterized groups with lower average error, although future cases remained difficult to predict."
    f["dates"]=dates_text+f" Across the six conditions, {int(dates.first_year.sum()):,} first-year endpoint records belonged to {unique:,} people, of whom {repeated:,} contributed two or more conditions. Table 1 and Figure 1 show the denominators for the date comparisons."
    f["overlap"]=(f"Of {m.first_year} first-year MI cases, {m.first_year_CAD} also had first-year CAD and {m.same_ICD_day_CAD} shared the exact date. All {m.target_prior} with prior MI REF had prior CAD REF. A further {m.CAD_only_prior} had prior CAD without prior MI REF. In HF, {hf.CAD_prior}/{hf.first_year} had prior CAD, whereas only {hf.target_prior}/{hf.first_year} had prior HF (Figure 6a).")
    f["history"]=(f"The full-anchor CAD score distinguished {cs.positive:.0f} strictly prior-REF cases from {cs.negative:.0f} cases without prior records. AUC was {native(cs)}. After excluding everyone with first-year MI, {no_mi.positive:.0f} prior-history and {no_mi.negative:.0f} comparison cases remained. AUC was {ci(no_mi)}. At the development-fixed cutoff of the separate screening score, {flags.positive:.0f} of {flags.N:.0f} flagged cases had prior REF. Adding the score to age, sex and lipid treatment changed AUC from {inc.reference_value:.3f} to {inc.model_value:.3f} (paired change {inc.difference:+.3f}, 95% CI {inc.lower:.3f} to {inc.upper:.3f}). Comparing only people with the same lipid-treatment status gave a metabolic score AUC of {treatment.estimate:.3f} (95% CI {treatment.lower:.3f}–{treatment.upper:.3f}) (Figure 2).")
    f["metabolites"]=(f"Of {feat.q.notna().sum()} testable metabolic measures, {(feat.q<.05).sum()} differed by prior REF history at FDR < 0.05. In very small VLDL, the standardized difference was {feat.loc['XS_VLDL_TG','mean_z_vs_no_prior']:+.2f} for triglyceride concentration and {feat.loc['XS_VLDL_TG.pct','mean_z_vs_no_prior']:+.2f} for triglyceride percentage. Each used its own standard deviation in the comparison group. The particle-size profiles and source-specific contrasts are shown in Figure 3.")
    f["mi"]=(f"For MI, the marginal history AUC was {native(ep.loc['mi'])}. The median score was {mp['median']:.3f} among {mp.N:.0f} people with prior MI. Among those without a prior MI record, it was {mc['median']:.3f} for the {mc.N:.0f} with prior CAD and {mn['median']:.3f} for the {mn.N:.0f} without prior CAD by REF (Figure 6b). Lipid treatment was reported by {mp.treated:.0f}/{mp.treatment_known:.0f}, {mc.treated:.0f}/{mc.treatment_known:.0f} and {mn.treated:.0f}/{mn.treatment_known:.0f} participants with known treatment in those groups. The CAD-only stratum was small.")
    f["mi"]+=f" Of {different.total_pairs:,.0f} prior-MI/comparison pairs, {100*different.share:.1f}% also contrasted a person with prior CAD against one without. Within that stratum concordance was {different.empirical_AUC:.3f}. Among the {shared.pairs:.0f} pairs sharing a prior CAD record it was {shared.empirical_AUC:.3f} (Figure S16)."
    f["af"]=(f"AF had {ep.loc['cvd_afib','positive']:.0f} history-positive and {ep.loc['cvd_afib','negative']:.0f} comparison cases. Among people without prior CAD by REF, the AF history AUC was {ci(no_cad)} ({no_cad.positive:.0f} prior AF and {no_cad.negative:.0f} comparison cases). In {afinc.test_known_N:.0f} participants with complete clinical covariates, the separate frozen score increased AUC from {afinc.reference_value:.3f} to {afinc.model_value:.3f} (paired change {afinc.difference:+.3f}, pointwise 95% CI {afinc.lower:.3f} to {afinc.upper:.3f}, Figures 6c and S15).")
    f["sparse"]=f"PAD, HF and ischemic stroke had {ep.loc['cvd_pad','positive']:.0f}, {hf_native.positive:.0f} and {ep.loc['stroke_i','positive']:.0f} history-positive metabolic test cases, respectively. Precision was insufficient to use those outcomes as corroborating history-classification evidence (Figure S7)."
    f["glm"]=(f"The conventional training cohort included {base.train_N:,} people and {base.train_events:,} events. REF screening removed {scr.removed_REF_prevalent:.0f} people with established CAD. Metabolic screening removed {scr.metabolic_or_random_exclusions:.0f} additional first-year training cases. In the baseline REF-eligible test set, AUC changed from {val('AUC',ref,old):.5f} to {val('AUC',ref,new):.5f} and mean predicted minus observed risk from {100*val('Calibration bias',ref,old):+.3f} to {100*val('Calibration bias',ref,new):+.3f} percentage points. In the broader ICD-eligible test set, AUC changed from {val('AUC',full,old):.5f} to {val('AUC',full,new):.5f} (Figure 4).")
    coefficients=cad["lasso_coefficients"].pivot(index="feature",columns="arm",values="coefficient")
    if {"GDF15","PCSK9"}.issubset(coefficients.index):
        gdf,pcsk=coefficients.loc["GDF15"],coefficients.loc["PCSK9"]
        if pd.notna([gdf[old],gdf[new],pcsk[old],pcsk[new]]).all():
            f["glm"]+=f" The standardized LASSO coefficient changed from {gdf[old]:.3f} to {gdf[new]:.3f} for GDF15 and from {pcsk[old]:.3f} to {pcsk[new]:.3f} for PCSK9. Each fit selected its penalty in validation."
    f["screen"]=(f"The stroke model showed an apparent AUC increase of {stroke.difference:.4f} beyond REF screening (95% CI {stroke.lower:.4f}–{stroke.upper:.4f}) in a test set with {stroke.cases:.0f} events. Only {scstroke.metabolic_or_random_exclusions:.0f} additional training case met the screening rule. The interval quantifies test-set uncertainty around two fitted models. Repeated training splits or refits would be required to establish that the screen reproducibly improves stroke prediction (Figure S15).")
    f["twins"]=(f"In the CAD-specific test cohort, average Brier error was {lo.Brier:.4f} in the lowest count band and {hi.Brier:.4f} in the highest. The high-minus-low difference after risk standardization was {count.difference:+.5f} (95% CI {count.lower:+.5f} to {count.upper:+.5f}). Adding twin support to a forecast of each participant’s future squared error changed its mean squared forecast error from {err.risk_only_MSE:.8f} to {err.twin_support_MSE:.8f} (Figures 5 and S11).")
    f["common"]=(f"Across six metabolic risk models, {cp.eligible_all:,} participants were eligible for all six and {cp.complete_known_all:,} had complete profiles and known outcomes for all six. Counts ranked almost the same people highly across diseases (Spearman correlation with CAD {cor.min():.4f}–{cor.max():.4f}). With CAD thresholds fixed at ≤{counts.loc['Low','low_at_most']:.0f} and >{counts.loc['High','high_above']:.0f}, the same {counts.loc['Low','N']:,.0f} low-count and {counts.loc['High','N']:,.0f} high-count participants contributed to each comparison (Figure 6d).")
    f["cases"]=(f"The high-count group had lower crude Brier error in {extent(lower)} models and higher error among future cases in {extent(worse)} (Figure S13). HF had a high-minus-low risk-standardized difference of {hf_common.difference:+.5f} (pointwise 95% CI {hf_common.lower:+.5f} to {hf_common.upper:+.5f}). Simultaneous intervals included zero for {extent(crosszero)} outcomes. The CAD-specific and common-cohort estimates use different eligibility criteria.")
    f["transfer"]=(f"In the {cp.known_all:,} common participants with known outcomes, the endpoint-specific model ranked MI and AF better than the CAD model, with paired AUC differences of {pmi.own_minus_CAD:+.3f} and {pa.own_minus_CAD:+.3f}, respectively (Figure S14). This comparison evaluates ten-year disease ranking separately from first-year history classification.")
    for j,t in enumerate(TRAITS):
        d=dates.loc[t]
        for k,v in dict(label=NAMES[t],N=f"{d.first_year:,}",target=f"{d.target_prior} ({100*d.target_prior/d.first_year:.1f}%)",cad=f"{d.CAD_prior} ({100*d.CAD_prior/d.first_year:.1f}%)",same=f"{d.same_ICD_day_CAD} ({100*d.same_ICD_day_CAD/d.first_year:.1f}%)").items():f[f"t{j}_{k}"]=v
    for i in range(1,7):
        a=legends[f"Fig{i}"];f["title"+str(i)]=f"Figure {i}. "+a["title"];f["legend"+str(i)]=a["legend"]
    if full_cad is not None:
        z=full_cad["counts"].query("hospital_band == 0").iloc[0]
        comp=full_cad["history_auc"]
        panel="met_bbc" if "met_bbc" in comp.panel.values else "met"
        selected=comp[(comp.panel==panel)&(comp.hospital_band==0)&(comp.history_band==0)]
        mol="metabolomic and routine blood" if panel=="met_bbc" else "metabolomic"
        census=f"Of {int(z.N):,} people with a first hospital CAD record after baseline, {int(z.prior):,} had an earlier REF, including {int(z.prior_after_first_year):,} first hospitalized after day 365."
        result=""
        for matched,phrase in [(False,"Overall AUC"),(True,"Within-treatment AUC")]:
            row=selected[selected.within_treatment==matched]
            if len(row) and np.isfinite(row.auc.iloc[0]):
                result+=f" {phrase} was {row.auc.iloc[0]:.3f}"
                if np.isfinite(row.lower.iloc[0]):result+=f" (95% CI {row.lower.iloc[0]:.3f}–{row.upper.iloc[0]:.3f})"
                result+="."
        f["abstract_methods"]=f"We studied all first post-baseline hospital CAD records and compared {mol} profiles in held-out families. Time bands for both prior REF and later hospitalization were determined separately in development families. We assessed protein risk prediction and family-matched prediction error across six cardiovascular outcomes."
        f["abstract_results"]=census+result+f" In first-year cases, the separate metabolic score increased AUC beyond age, sex and lipid treatment from {inc.reference_value:.3f} to {inc.model_value:.3f}. High twin counts corresponded to higher error among eventual cases in {extent(worse)} models."
        f["abstract_conclusions"]="Recorded coronary history extended across the distribution of time to first hospitalization. Baseline molecular associations must be interpreted in light of treatment and prior care."
        f["dates"]=census+" "+f["dates"]
        f["history"]=f"Across full follow-up we evaluated {mol} profiles on the frozen family split."+result+" Supplementary Figures 17 and 21 show training-derived time bands, the joint date distribution and history discrimination in each time cell. "+f["history"]
    folder=Path(__file__).parent
    save_word(folder/"ehj_manuscript_template.docx",stage/"Manuscript.docx",f)
    abstract=[("Background and Aims",f["abstract_background"]),("Methods",f["abstract_methods"]),("Results",f["abstract_results"]),("Conclusions",f["abstract_conclusions"])]
    if sum(len(v.split()) for k,v in abstract)>250:raise ValueError("Abstract exceeds 250 words")
    ga=[("Key Question","Do baseline metabolites reveal prior coronary history in first-year hospital cases, and does having more matched twins identify people whose future cardiovascular outcomes are easier to predict?"),
        ("Key Finding",f"CAD history discrimination persisted after excluding first-year MI. Across six outcomes, many matched twins identified lower mean error in {extent(lower)} models and higher error among future cases in {extent(worse)}."),
        ("Take-home Message","Interpret a molecular history flag in light of prior diagnoses and treatment. Report case-specific error and event coverage alongside the number of comparable reference participants.")]
    for fn,title,paragraphs in [("Abstract","Abstract",abstract),("Graphical_abstract_text","Structured graphical abstract",ga)]:
        fields={"title":title,**{f"p{i}":k+". "+v for i,(k,v) in enumerate(paragraphs)}}
        fields.setdefault("p3","")
        save_word(folder/"ehj_abstract_template.docx",stage/(fn+".docx"),fields)
