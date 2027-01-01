"""Publish the complete challenge tables. Do not select by observed P or effect size."""
import pandas as pd
import numpy as np
from pqtl_report import workbook,plt
from proxy_report import save,theme,C
from html import escape

notes=[
('Coverage counts','Rows per trait and assay. The common joint test count is repeated across assays. Zero may be by design, e.g. no protein genetics in NMR. Check assay and challenge status, then the detailed CSV.'),
('Anonymous targets','stress_tube and stress_joint_tube scale each held-out sample using discovery constants alone. The paired owner_adjusted contrast subtracts the old owner-residualized accuracy. The shuffled_mean column uses one random relabelling for QC and is not an inferential test.'),
('Strata','Same total, sex, age band and disease PGS band. Additional components use their exact point value. Fewer matches and ties reduce the effective sample. Never smoking requires the recorded category.'),
('Models','Composition uses all component splines. Behaviour adjusts for all four physiology scores. Behaviour without nicotine also removes nicotine from predictors and adjusts its effect on the target. No disease outcome informs plasma assignment.'),
('Random controls','Random PC1 modules preserve all group sizes. One null regroups the same markers. A second draws random markers from the assay. Conditional random reference distributions, not permutation tests of exposure independence.'),
('Stability','Codes 300–599 repeat the replicated screen, marker selection, k-means, PC1 and decoding, using frozen original assay QC. Membership Jaccard and adjusted Rand index (ARI) quantify recovery. Modules align by maximum overlap. Test correlation is evaluated only after matching.'),
('Deletion','Delta is full minus reduced assignment accuracy. Remove one module, protein, or the full listed gene subset with fixed molecular loadings, then refit the linear decoder. Shared gene sets are collapsed. Deletion estimates dependence on markers, not pathway activity or causation.'),
('Genetic gain','On the same observed test rows, compare IPCW correlations with M4 error. Signed change is the sum of the rescaling term and the subtracted genetic covariance term. The absolute change is descriptive. The two-sided P value refers to signed change. Internal COJO discovery overlap remains.'),
('Omit one score','course_ablation fits both the profile and the mean anew on the same remaining seven scores. C and disease PGS are unchanged. Gain is mean minus profile Brier loss. Attenuation is the full eight-score gain minus that gain. The two columns of P values have separate BH families.'),
('Continuous measures','The condition_on_values analysis adds raw physiology splines and missing indicators to BOTH eight-score comparators. Joint axis Cox tests labelled _values use this same set. Clipping and imputation are fitted before testing. Check clinical_values for actual coverage.'),
('Course','Cox tests use Breslow ties with family-clustered nuisance-projected score contributions. Death is a competing event and ends cause-specific follow-up. The one-step log-hazard coefficient is a diagnostic and is not a fitted hazard ratio. Full follow-up uses available disease-specific dates.'),
('Discordance','One person per family, same total and matched covariate bands. After matching retain pairs with one observed case and one observed control. IPCW uses the product of individual weights. Directions fitted on codes 300–599. Only the first pairing has inference. Repeats share participants.'),
('Donors','Clinical error is the squared residual for an assay-free risk model fitted on codes 300–599. Each test participant borrows a weighted average of 32 donor losses from codes 600–799 with ten prior units. Outcome error is not a clinical probability. Positive improvement means better loss prediction, conditional on donors.'),
('Multiplicity','BH adjustments are separate by CSV across all emitted disease, platform and contrast rows. Different windows, marker sets, diseases and draws overlap. These analyses are exploratory.'),
('Coverage','The test sample has been inspected during development. Validation against a genuinely untouched population is required before predictive or mechanistic claims.')]
def export(out,tables_only=False):
    data={p.stem:pd.read_csv(p,low_memory=False) for pref in ['stress_','course_'] for p in sorted(out.glob(pref+'*.csv'))}
    data['Coverage']=pd.read_csv(out/'analysis_coverage.csv')
    if 'course_repeats' in data:
        v=data['course_repeats']
        q=v.groupby(['Y','scope','marker']).accuracy.agg(repeats='size',median='median',minimum='min',maximum='max').reset_index()
        data['course_stability']=q;q.to_csv(out/'course_stability.csv',index=False)
    if tables_only:return
    workbook(out/'Evidence.xlsx',{'Interpretation':pd.DataFrame(notes,columns=['Table','Reading']),**data})
    figs=[]
    get=lambda k:data[k][data[k].Y.eq('cvd_cad')] if k in data else pd.DataFrame()
    with plt.rc_context(theme):
        s=get('stress_tube');a=get('stress_random_draws')
        if len(s) and len(a) and 'estimate' in s:
            t=s[s.task.eq('composition')&s.panel.eq('YS')&s.status.eq('ok')]
            if len(t):
                fig,(ax,b)=plt.subplots(1,2,figsize=(7.65,3.86),layout='constrained')
                order=['total','nicotine','nonHDL','nicotine_nonHDL','physiology','physiology_nicotine','never_smokers']
                lab=['Basic','Nicotine','Non-HDL','Both','Physiology','Phys. + nicotine','Never smokers']
                assays=[k for k in ('prot','met') if k in set(t.platform)]
                for j,k in enumerate(assays):
                    d=t[t.platform==k].set_index('match').reindex(order)
                    ax.bar(np.arange(len(d))+.38*(j-(len(assays)-1)/2),100*d.estimate-50,.36 if len(assays)>1 else .61,color=C[j],label={'prot':'Protein','met':'NMR'}[k])
                ax.set_xticks(np.arange(len(order)),lab,rotation=55,ha='right')
                observed=set(t.match)
                for j,group in enumerate(order):
                    if group not in observed:
                        ax.text(j,.035,'n/a',transform=ax.get_xaxis_transform(),fontsize=6,ha='center')
                lo,hi=ax.get_ylim()
                ax.set_ylim(lo,hi+.20*(hi-lo))
                ax.set_ylabel('Accuracy above chance (percentage points)')
                ax.legend(ncols=2,fontsize=7,loc='upper center');ax.set_title('a   Unlinked samples',loc='left')
                z=a[a.platform.eq(assays[0]) & a.target.eq('tube')]
                for k,col in zip(['assay_pool','same_markers'],C[:2]):
                    v=z[z.null==k]
                    if len(v):b.hist(100*v.accuracy,bins=12,color=col,alpha=.7,label=k.replace('_',' '))
                if len(z):b.axvline(100*z.observed.iloc[0],color='black',lw=1.3,label='guided')
                b.set(xlabel='Assignment accuracy (%)',ylabel='Random draws')
                b.set_title('b   Random '+('protein' if assays[0]=='prot' else 'metabolite')+' groupings',loc='left');b.legend(fontsize=7)
                figs.append(save(fig,out,'Fig_Specificity'))
        ab=data.get('course_ablation',pd.DataFrame())
        if 'delta_auc' in ab and (ab.status.eq('ok')&ab.Y.isin(['cvd_cad','cvd_afib','stroke_i'])).any():
            table=ab[(ab.status=='ok')&ab.Y.isin(['cvd_cad','cvd_afib','stroke_i'])].copy()
            table['column']=np.where(table.analysis.eq('condition_on_values'),'values',table.omit)
            frame=table.pivot(index='Y',columns='column',values='delta_auc').reindex(columns=['none','diet','pa','smoke','sleep','bmi','nonhdl','hba1c','bp','values'])
            frame=frame.sort_values('none',ascending=False)
            fig,ax=plt.subplots(figsize=(7.6,max(2.6,.30*len(frame)+1.75)),layout='constrained')
            z=frame.to_numpy()*1000
            vmax=max(1,np.nanmax(abs(z)))
            from matplotlib.colors import LinearSegmentedColormap
            pal=LinearSegmentedColormap.from_list('gain',['#eb9d68','#f9f9f5','#50bbad'])
            ax.imshow(z,vmin=-vmax,vmax=vmax,aspect='auto',cmap=pal)
            ax.set_xticks(range(10),['Full','Diet','Activity','Nicotine','Sleep','BMI','Non-HDL','HbA1c','BP','+ Values'],rotation=32,ha='right')
            ax.set_yticks(range(len(frame)),frame.index)
            for (i,j),v in np.ndenumerate(z):
                if np.isfinite(v):ax.text(j,i,f'{v:.1f}',ha='center',va='center',fontsize=7,color='black')
            ax.set_title('AUC gain × 1,000    |    Full, omit one score, or adjust for raw values',loc='left',fontsize=10)
            figs.append(save(fig,out,'Fig_Ablation'))
        a=get('stress_genetic_gain')
        if 'scaling_term' in a and a.status.eq('ok').any():
            a=a[a.status.eq('ok')]
            fig,(ax,b)=plt.subplots(1,2,figsize=(7.25,3.15),layout='constrained')
            for hi,c in [(False,'#95a4b5'),(True,C[0])]:
                v=a[a.high_genetic.eq(hi)]
                ax.scatter(v.raw_r,v.adjusted_r,c=c,s=9,alpha=.68,label='R² ≥ 0.20' if hi else 'R² < 0.20')
                b.scatter(v.scaling_term,v.subtracted_signal,c=c,s=9,alpha=.68)
            end=np.nanmax(abs(a[['raw_r','adjusted_r']].values))
            ax.plot([-end,end],[-end,end],ls=':',lw=.7,c='black')
            ax.set(xlabel='Original correlation',ylabel='Adjusted correlation')
            ax.legend(fontsize=7);ax.set_title('a   Association with CAD residual',loc='left')
            b.set(xlabel='Rescaling term',ylabel='Removed covariance term')
            b.set_title('b   Components of signed change',loc='left')
            figs.append(save(fig,out,'Fig_Genetic_Gain'))
    lines=['See Evidence.xlsx for support, null distributions, family-disjoint follow-up and all comparisons.']
    for r in get('stress_stability').itertuples():
        if r.status=='ok':
            lines.append(f'CAD {r.platform} shared {int(r.common)} markers across discovery splits. Original accuracy {r.original:.1%}, repeat {r.repeat:.1%}.')
    with (out/'Results.md').open('a') as f:f.write('\n## Molecular specificity and clinical follow-up\n\n'+'\n\n'.join(lines)+'\n')
    h=out/'index.html'
    panel='<h2>Molecular specificity and clinical follow-up</h2><a href="Evidence.xlsx">Evidence.xlsx</a>'+''.join('<p>'+escape(s)+'</p>' for s in lines)
    for k in figs:panel+=f'<a href="{k}.pdf">PDF</a> · <a href="{k}.svg">SVG</a><img src="{k}.svg">'
    h.write_text(h.read_text()+panel)
