"""Only M1 to M4 are primary risk models. Full estimates are reported regardless of sign."""
import numpy as np
import pandas as pd
from html import escape
from pqtl_report import plt,workbook
from proxy_report import save,theme,C
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Patch

refs=['Lloyd-Jones et al. Circulation 146, e18–e43 (2022). doi:10.1161/CIR.0000000000001078',
      'Souaiaia et al. Distinct genetic architecture in the tails of complex traits. Nature 655, 676–684 (2026). doi:10.1038/s41586-026-10516-5']
instructions={
'four':[
('Comparison','M3 minus M1 and M4 minus M2 test disaggregation without and with disease PGS. M2 minus M1 and M4 minus M3 measure incremental PGS information. The same test families are used.'),
('Specification','C = age, sex, TDI, available PCs and age terms. Standard LE8 includes nicotine. Deficit = 1 minus score/100. M3 and M4 use separate piecewise linear terms with knots .2, .5 and .8 and all 28 pair products. M4 adds the endpoint PGS, its eight products and nicotine × BMI × PGS.'),
('Blocks','Secondary refits hold C and PGS status fixed. Sequential paired AUC gains reflect separate linear terms, nonlinear terms, component products, then PGS products where applicable. The sum equals the total contrast. Attribution depends on order.'),
('Estimation','Fixed horizon IPCW logistic regression. Codes 0–599 fit, 600–699 tune shrinkage using Brier loss, 700–799 calibrate and 800–999 test. Continuous controls use ridge and R². Check calibration fallback in coefficients. Standardization precedes penalized estimation.'),
('Uncertainty','Paired family bootstrap percentile intervals, conditional on trained models. Two-sided normal P using bootstrap SD. Positive loss_reduction favours the listed model. BH by table over all requested outcomes and contrasts. Not external validation.'),
('Reference',refs[0])],
'tail':[
('Reference',refs[1]),
('Design','This is a clinical tail analysis motivated by genetic heterogeneity. No claim about genetic architecture follows from a tail risk contrast. Thresholds from fitting families only. All ties retained. BP uses the upper percentile of maximum SBP/DBP mid-rank.'),
('Primary','Any_of_3 at P95, same_total. Also evaluate two extremes, individual measures, P99, zero points, and totals at or above the fit mean (masked). Any_of_3 and At_least_2 require all three measurements.'),
('Twin match','Same eight-score sum, sex, five-year age and PGS band. Match without replacement using age and PGS distance. One person per family within a comparison. These are matched peers.'),
('Follow-up','Exploratory checks selected after viewing the prior YGB run. CVD and measured SBP P95/P99 or zero BMI and BP scores versus neither zero. Match again among those still observed and event-free after two years. Retain the baseline cut and original horizon.'),
('SBP','Compare identical total with the same BP points, identical remaining seven, and all eight points identical. Quantify the added M4 log odds for the flag or per 10 mmHg above threshold. Each term is nonnegative. Compare with the binary rule at equal alert counts.'),
('Estimates','IPCW risk ratios and differences use paired influence functions. The two discordant counts use pairs with both outcomes known. Exact binomial P for the counts is separate. Report match retention. Draws after the first only describe sensitivity to ordering.'),
('Pair ranking','Among pairs with one known incident event and one known non-event, compare correct ranking by each method with half credit for ties. Paired differences versus M1 and M4 use products of individual IPCW and disjoint pairs. Intervals require at least 30 effective pairs.'),
('Highlight','Requires supported estimates, RD ≥0.10, RR ≥1.5, lower RR bound >1 and q<0.05. Not a clinical recommendation. All results are retained.'),
('Evaluation','Veto flags everyone above the threshold. Compare PPV and recall with the same number of M1, M4 or eligible penalized alerts. Within flagged participants the veto is constant. Nonnegative additional log odds fitted on M4 offsets for each component and multiple flags use fitting families only. Brier gain compares each ranking against M4.')],
'biom':[
('Question','Can bb_ and bc_ assays plus NMR replace four questionnaire inputs? Fit separate proxies for sleep, diet, activity and alcohol. Repeat with nicotine replacing alcohol for standard LE8. The four physiology scores are unchanged.'),
('Sample','All comparisons use the same assay and questionnaire overlap within each endpoint. Paired subgroup estimates should not be subtracted from full-cohort estimates.'),
('Roles','Only biomarker values predict the questionnaire targets. Selection and transformations exclude disease, PGS, test labels and validation outcomes. Training participants receive out-of-fold estimates. Other families receive the average of the frozen outer fits.'),
('Weights','Each fold model predicts points. Apply log1p to nonnegative concentrations, subtract the listed center, divide by scale, fill missing standardized values with zero, multiply by coefficient and sum with intercept. Clip to 0–100 before averaging. No marker means intercept only.'),
('Selection','Each inner split screens and normalizes afresh. Select LASSO or elastic net by questionnaire mean squared error before clipping. Fold frequency and sign agreement summarize stability across partly overlapping training subsets.'),
('Recovery','R² compares with the fit mean. conditional_R2 compares a control regression on C plus four physiological scores to one adding the corresponding proxy. The target is the questionnaire. External behaviour measurements would be needed to establish validity.'),
('Outcome','Same profile specification and PGS status for both versions of each comparison. Assess combined versus questionnaire, four physiological scores alone, routine blood only and NMR only. Excluding lipoproteins uses a name-based screen, documented in the script. Positive gain indicates improved AUC.'),
('Replacement','For the alcohol definition, replace one answer at a time with its combined proxy, retaining the other three answers. The gain in biom_replace_one is measured against all four questionnaires with the same physiology and PGS status.'),
('Signatures','The five leading markers in each panel and domain are ordered by outer-fold selection frequency and then absolute mean coefficient including zeros. Inspect sign agreement, missingness and the complete fold weights before interpreting.'),
('Scope','Biomarker-derived scores can reflect latent disease, treatment or correlated physiology. AUC gain alone cannot establish behavioural measurement accuracy. Medication and diagnosis history may still inform physiology scoring.'),
('Inference','Intervals use common family bootstrap draws. P uses paired bootstrap SD. BH by result table. Sensitivity comparisons share participants.')]}
instructions['standard']=[('Population','Original nicotine definition. Alcohol dose or status is not needed. All scores on this tab use this common population.')]+instructions['biom'][2:]
instructions['standard']=[r for r in instructions['standard'] if r[0]!='Replacement']
instructions['biom'].insert(0,('Population','This is the smaller overlap cohort for alcohol. Even the nicotine bridge in this workbook requires valid alcohol data. See Standard for the full original LE8 population.'))
for name in ('standard','biom'):
    instructions[name].extend([
    ('Probes','Each candidate is a single marker or a prespecified small panel allowed in the fold-wise model of one behaviour. In probes, require estimable and check the frequency of within-panel selection. The five-marker activity probe uses CRP and the separate pa_fixed5 panel uses citrate. All probes are exploratory.'),
    ('Physical activity','Test individual markers by fitting PA points from one assay, then substituting only PA in the risk model. Also test omission, retention plus a proxy, and refits after removing selected markers. This is a post hoc sensitivity analysis.'),
    ('Candidate panel','pa_fixed5 is restricted to bb_VITD, met.GlycA, met.Citrate, bb_APOA and bb_GGT if all available. Penalization may select fewer. No new test-set screening.'),
    ('Clinical sensitivity','The raw contrast additionally adjusts both arms for available baseline BMI, SBP, DBP, non-HDL and HbA1c. Use it to check for residual physiological signal.'),
    ('Score direction','Positive coefficients predict higher health points. Marker-specific effects are conditional on correlated assays. Fold frequency is descriptive, not independent replication.')])

def validation_book(out,tables_only):
    guide=[('Cohorts','Clinical includes all eligible subjects. Standard needs eligible blood assays and nicotine-based LE8. Common also requires valid alcohol information. No outcome PGS or disease is used to fit behaviour proxies.'),
      ('Outer folds','Each family is held out exactly once. Ten fixed groups rotate over fit (7), tune (1), calibration (1), test (1). Scaling and censoring are re-estimated in every fold. Incomplete rotations are flagged, never pooled.'),
      ('Proxy nesting','Within each fitting split, further split families for stacking. Each training row receives a proxy fitted without its stacking group. Tune the marker screen and elastic net separately within each of those fitting sets. All remaining families receive the mean of the resulting proxy predictions.'),
      ('Inference','Pooled out-of-fold paired AUC changes use mid-rank ties, IPCW and family-clustered influence functions. Brier gain above zero favours the first model. CI and P condition on trained models and weights. Overlapping training sets prevent interpreting folds as independent studies.'),
      ('Stability','Compare pooled estimates with the average of fold-specific AUC changes and number of positive folds. BH within each contrasts table. No external validation. Inspect calibration and effective support.'),
      ('Terms','clinical = M1 to M4. standard = original nicotine panel. common = alternative alcohol panel. See separate fixed-split workbooks for coefficient lists. Fold training, tuning and selection frequency are available as CSV.')]
    data={}
    for k in ('cvclinical','cvstandard','cvcommon'):
        for tab in ('coverage','folds','performance','contrasts','paired','recovery','stability'):
            f=out/(k+'_'+tab+'.csv')
            if f.exists():data[f.stem]=pd.read_csv(f)
    if data and not tables_only:workbook(out/'Validation.xlsx',{'Guide':pd.DataFrame(guide,columns=['Item','Meaning']),**data})
    return data

def export(out,tables_only=False):
    validation=validation_book(out,tables_only)
    frames={}
    for prefix in instructions:
        tables={'Guide':pd.DataFrame(instructions[prefix],columns=['Topic','Interpretation'])}
        for f in sorted(out.glob(prefix+'_*.csv')):
            a=pd.read_csv(f,low_memory=False);frames[f.stem]=a
            tables[f.stem]=a
        if not tables_only:
            workbook(out/(prefix.title()+'.xlsx'),tables)
    if tables_only:return
    figs=[]
    def cad(key):
        z=frames.get(key,pd.DataFrame())
        return z[z.Y.eq('cvd_cad')] if len(z) else z
    with plt.rc_context(theme):
        roc=cad('four_ROC')
        if len(roc):
            fig,(ax,b)=plt.subplots(1,2,figsize=(7.3,3.45),layout='constrained')
            ax.plot([0,1],[0,1],ls=':',color='#888888',lw=1)
            b.plot([0,1],[0,1],ls=':',color='#888888',lw=1)
            mx=.02
            for i,k in enumerate(['M1','M2','M3','M4']):
                a=roc[roc.model.eq(k)]
                p=cad('four_models').set_index('model').loc[k,'AUC']
                ax.plot(a.FPR,a.TPR,color=C[i],label=f'{k}  {p:.3f}',lw=1.55,ls=['-','--','-.','-'][i])
                a=cad('four_calibration');a=a[a.model==k]
                mx=max(mx,a['mean'].max(),a.risk.max())
                b.plot(a['mean'],a.risk,color=C[i],marker=['o','^','s','D'][i],ms=4,lw=1,label=k)
            ax.legend(loc='lower right');b.legend(loc='upper left')
            ax.set(xlabel='False-positive rate',ylabel='True-positive rate',xlim=(0,1),ylim=(0,1))
            b.set(xlabel='Predicted risk',ylabel='Observed risk',xlim=(0,1.09*mx),ylim=(0,1.09*mx))
            ax.set_title('a    CAD discrimination',loc='left');b.set_title('b    Calibration by decile',loc='left')
            figs.append(save(fig,out,'Fig1_Four'))
        z=cad('tail_matches')
        if len(z):
            key=['BMI','LDL','BP','Any_of_3','At_least_2']
            a=z[(z.percentile==95)&(z.scope=='same_total')].set_index('rule').reindex(key)
            if a.pairs.fillna(0).sum()>0:
                fig,(ax,b)=plt.subplots(1,2,figsize=(7.4,3.5),layout='constrained')
                idx=np.arange(len(a));labs=['BMI','LDL','BP','Any','Multiple']
                for j,(v,c) in enumerate([('flag_risk',C[1]),('reference_risk',C[0])]):
                    ax.bar(idx+.37*(j-.5),100*a[v],.36,color=c,label=['Extreme','Peer'][j])
                b.bar(idx,a.flag_only,color=C[1],width=.62,label='Extreme only')
                b.bar(idx,a.reference_only,bottom=a.flag_only,width=.62,color=C[0],label='Peer only')
                for axis,title,y in [(ax,'a    Risk in same-score pairs','CAD risk (%)'),(b,'b    One event per pair','Discordant pairs')]:
                    axis.set_xticks(idx,labs);axis.set_ylabel(y);axis.set_title(title,loc='left')
                    axis.set_ylim(0,axis.get_ylim()[1]*1.31)
                    axis.legend(ncols=2,loc='upper center',fontsize=7)
                    for j,v in enumerate(a.pairs.fillna(0)):
                        if not v:axis.text(j,.04,'n/a',transform=axis.get_xaxis_transform(),ha='center')
                figs.append(save(fig,out,'Fig2_Twins'))
        v=cad('biom_specificity')
        if len(v):
            fig,(ax,b)=plt.subplots(1,2,figsize=(7.65,3.9),layout='constrained',gridspec_kw={'width_ratios':[1,1.05]})
            domains=['sleep','diet','pa','alcohol','smoke'];labels=['Sleep','Diet','Activity','Alcohol','Nicotine']
            mat=v[v.panel=='combined'].pivot(index='domain',columns='target',values='r').loc[domains,domains].values
            cmap=LinearSegmentedColormap.from_list('signed',['#f2a979','#f7f9f8','#47b1a8'])
            ax.imshow(mat,cmap=cmap,vmin=-.6,vmax=.6)
            ax.set_xticks(range(5),labels,rotation=38,ha='right');ax.set_yticks(range(5),labels)
            for (i,j),val in np.ndenumerate(mat):
                ax.text(j,i,f'{val:.2f}' if np.isfinite(val) else 'n/a',ha='center',va='center')
            ax.set(xlabel='Reported behaviour',ylabel='Predicted behaviour')
            ax.set_title('a    Held-out correlations',loc='left')
            v=cad('biom_performance')
            keys=['physiology','alcohol_questionnaire','alcohol_routine','alcohol_combined']
            for j,g in enumerate([False,True]):
                t=v[v.PGS==g].set_index('model').reindex(keys)
                b.scatter(np.arange(4)+.12*(j-.5),t.AUC,s=42,marker=['o','^'][j],c=C[j],label=['No PGS','With PGS'][j])
            b.set_xticks(range(4),['Physiology','Survey','Blood','Blood + NMR'],rotation=34,ha='right')
            b.set_ylabel('CAD area under the ROC curve');b.margins(y=.33);b.legend(ncols=2,loc='upper center',fontsize=7)
            b.set_title('b    Alcohol definition',loc='left')
            figs.append(save(fig,out,'Fig3_Proxies'))
        figs.extend(validation_plots(frames,validation,out))
    notes=['# LE8 | Four models, matched tails and blood proxies','See Four.xlsx, Tail.xlsx and Biom.xlsx. All contrasts are paired within their own evaluation samples.']
    for k in ['four_contrasts','biom_contrasts']:
        a=cad(k)
        for r in a.itertuples():
            if k=='biom_contrasts' and (r.model!='alcohol_combined' or r.reference!='alcohol_questionnaire'):continue
            marker=(' with PGS' if r.PGS else ' without PGS') if k=='biom_contrasts' else ''
            notes.append(f'CAD {r.model} vs {r.reference}{marker}. AUC change {r.gain:+.4f} (95% CI {r.lower:+.4f} to {r.upper:+.4f}).')
    w=cad('tail_matches')
    if 'highlight' in w:
        for r in w[w.highlight==True].itertuples():
            notes.append(f"CAD {r.rule} {('P'+str(r.percentile)) if r.percentile else 'zero points'} {r.scope}. {r.pairs} matches, RR {r.RR:.2f}, RD {100*r.risk_difference:.1f} percentage points.")
        if not w.highlight.any():notes.append('CAD had no supported twin comparison meeting both effect thresholds and the multiplicity criterion.')
    if (out/'CVD.csv').exists():
        notes.insert(1,'CVD.xlsx and CVD.csv cover the three cardiovascular outcomes. Other traits are sanity checks only. PGS discovery overlap and repeated use of the test data limit interpretation.')
        for r in pd.read_csv(out/'CVD.csv').itertuples():
            if r.Y!='cvd_cad':notes.append(f'{r.outcome}. M3 minus M1 {r.M3_M1_gain:+.4f}. M4 minus M2 {r.M4_M2_gain:+.4f}.')
    for key in ('standard','biom'):
        for tab in ('contrasts','replace_one'):
            a=frames.get(key+'_'+tab,pd.DataFrame())
            for r in a.itertuples():
                if r.Y not in ('cvd_cad','cvd_afib','stroke_i') or not r.PGS:continue
                arm='nicotine' if key=='standard' else 'alcohol'
                if r.reference!=arm+'_questionnaire' or r.model not in (arm+'_combined','replace_pa',arm+'_without_lipoproteins'):continue
                notes.append(f'{r.Y} {key} + PGS, {r.model} versus {r.reference}. N={r.N}, ΔAUC {r.gain:+.4f} ({r.lower:+.4f} to {r.upper:+.4f}), q={r.q_across_requested:.3g}.')
    if validation:
        for k,a in validation.items():
            if k.endswith('_coverage'):
                for r in a.itertuples():
                    notes.append(f'{r.Y} {r.cohort}. OOF coverage {r.n_once}/{r.n}, {r.completed}/10 completed.')
    notes+=refs
    (out/'Results.md').write_text('\n\n'.join(notes)+'\n')
    s='<meta charset="utf-8"><style>body{max-width:900px;margin:4% auto;font:16px/1.55 sans-serif}img{width:100%}a{color:#13575b}</style><h1>LE8 analyses</h1>'
    s+=' · '.join('<a href="'+n+'">'+n+'</a>' for n in ['CVD.xlsx','CVD.csv','Validation.xlsx','Standard.xlsx','Four.xlsx','Tail.xlsx','Biom.xlsx','analysis_coverage.csv'] if (out/n).exists())
    s+=''.join('<p>'+escape(t)+'</p>' for t in notes[1:])
    for k in figs:s+=f'<p><a href="{k}.pdf">PDF</a> · <a href="{k}.svg">SVG</a></p><img src="{k}.svg">'
    (out/'index.html').write_text(s)

def validation_plots(frames,cv,out):
    """In each panel keep standard LE8 and alternate cohort separate."""
    charts=[]
    pools=[('standard','Standard LE8'),('biom','Alcohol variant')]
    labels={'cvd_cad':'CAD','cvd_afib':'AF','stroke_i':'Stroke'}
    panels=[(k,label) for k,label in pools if k+'_replace_one' in frames]
    if panels and 'cvd_cad' in set(frames[panels[0][0]+'_replace_one'].Y):
        fig,axes=plt.subplots(1,len(panels),figsize=(7.9,3.65),layout='constrained',squeeze=False)
        for i,(prefix,lab) in enumerate(panels):
            ax=axes[0,i]
            vals=frames[prefix+'_replace_one'];y=vals[vals.Y.eq('cvd_cad')&vals.PGS.eq(True)]
            rec=frames[prefix+'_recovery'];rec=rec[rec.Y.eq('cvd_cad')&rec.panel.eq('combined')]
            y=y.merge(rec[['domain','R2']],on='domain').reset_index(drop=True)
            x=np.arange(len(y))
            colors=[C[j] for j in range(len(y))]
            ax.bar(x,y.gain*1000,color=colors,width=.62)
            for j,r in y.iterrows():
                if np.isfinite(r.lower+r.upper):
                    ax.plot([j,j],[r.lower*1000,r.upper*1000],color='black',lw=1)
                ax.scatter(j,r.gain*1000,c='white',s=19,edgecolor='black',lw=.8,zorder=3)
            ax.set_xticks(x,[{'pa':'Activity','smoke':'Nicotine'}.get(k,k.capitalize())+'\n'+f'{100*v:.1f}%' for k,v in zip(y.domain,y.R2)])
            ax.axhline(0,c='black',lw=.5)
            ax.set_title('ab'[i]+'    '+lab,loc='left')
            ax.set_xlabel('Replaced input and its held-out R²')
            ax.set_ylabel('CAD AUC change × 1,000 (with PGS)')
            if len(y) and 'N' in y:
                ax.text(.98,.96,'n = '+format(int(y.N.iloc[0]),','),ha='right',va='top',transform=ax.transAxes)
            ax.margins(y=.23)
        charts.append(save(fig,out,'Fig4_Behaviours'))
    rows=[];names=[]
    for key,label,target in [('cvclinical','Score','M4'),('cvstandard','Nicotine','nicotine_combined'),
                              ('cvcommon','Alcohol','alcohol_combined')]:
        d=cv.get(key+'_paired')
        if d is None:continue
        for trait,t in labels.items():
            ref='M2' if key=='cvclinical' else target.replace('combined','questionnaire')
            mode='clinical' if key=='cvclinical' else 'with_PGS'
            h=d[(d.Y==trait)&(d.model==target)&(d.reference==ref)&(d['mode']==mode)]
            if h.fold.nunique()!=10:continue
            rows.append(h.sort_values('fold').gain.values*1000)
            names.append(t+' · '+label)
    if rows:
        z=np.vstack(rows)
        fig,ax=plt.subplots(figsize=(8,1.22+.38*len(z)),layout='constrained')
        vmax=max(1,np.max(abs(z)))
        pal=LinearSegmentedColormap.from_list('gain',['#ed9e79','#fafaf7','#61c3b1'])
        ax.imshow(z,aspect='auto',vmin=-vmax,vmax=vmax,cmap=pal)
        ax.set_yticks(range(len(names)),names)
        ax.set_xticks(range(10),np.arange(1,11))
        ax.set_xlabel('Held-out family fold')
        ax.set_title('Change in AUC × 1,000 with PGS',loc='left')
        for (i,j),v in np.ndenumerate(z):ax.text(j,i,f'{v:+.1f}',ha='center',va='center',fontsize=7)
        charts.append(save(fig,out,'Fig5_FoldStability'))
    return charts
