"""Joined benchmark *inventory*, never subtract AUROCs across cohorts or horizons."""
import json,html,shutil
from pathlib import Path
import pandas as pd
import numpy as np
from metrics import bh
from cvd import CVD

def references(root,flux):
    base=Path(flux)
    if base.name=='data' and base.parent.name=='main':base=base.parents[1]
    values=[dict(source='HealthFlux v3 preprint',endpoint='1256 diseases and death',metric='recorded_auroc',
                 value=.832,horizon=5,scope='Published macro average. Not a CAD AUROC.',doi='10.64898/2026.09.19.26363460'),
            dict(source='Fusco et al.',endpoint='1312 selected associations',metric='fraction_stronger',
                 value=.88,scope='Not discrimination. Primary protein adjustment.',doi='10.1038/s41588-026-02822-5')]
    for model in ('flux','lightgbm','histgb','logistic','rollout.5y'):
        path=base/'main'/(model+'.metrics.tsv')
        if not path.exists():continue
        df=pd.read_csv(path,sep='\t')
        if 'split' in df:df=df[df.split.eq('test')]
        if not {'endpoint','horizon_years','recorded_auroc','ipcw_auroc'}<=set(df):continue
        for h,a in df.groupby('horizon_years'):
            for metric in ['recorded_auroc','ipcw_auroc']:
                scope='Independent YGB benchmark. ICD3, distinct risk set and time origin.'
                values.append(dict(source=model,metric=metric,endpoint='macro',horizon=h,value=a[metric].mean(),
                                   evaluable=a[metric].count(),scope=scope))
                for r in a[a.endpoint.isin(['I20','I21','I22','I23','I24','I25','I48','I63'])].itertuples():
                    values.append(dict(source=model,metric=metric,endpoint=r.endpoint,horizon=h,value=getattr(r,metric),
                        events=getattr(r,'recorded_cases',None),N=getattr(r,'n',None),scope=scope))
    ab=base/'paper/main/ablations.tsv'
    if ab.exists():
        for r in pd.read_csv(ab,sep='\t').itertuples():
            values.append(dict(source='flux',metric='ablation_minus_full_AUROC',endpoint=r.variant,value=r.mean_delta,
                               horizon=5,evaluable=r.endpoints,lower=r.lower,upper=r.upper,scope='Paired changes across endpoints.'))
    p=root/'1.pgs/Fig5.xlsx'
    if p.exists():
        df=pd.read_excel(p,sheet_name='Performance')
        for r in df.itertuples():
            for k in ['auc_raw','auc_adjusted']:
                if hasattr(r,k):
                    values.append(dict(source='1.pgs',metric=k,endpoint=r.endpoint,value=getattr(r,k),
                                events=getattr(r,'test_cases',None),N=getattr(r,'test_n',None),
                                scope='Protein subcohort only. Read Fig5.xlsx for filters and protocol.'))
    for source in ('flux','1.pgs'):
        if not any(r['source']==source for r in values):
            values.append(dict(source=source,scope='No local estimate in configured directory'))
    return pd.DataFrame(values)

def export(out,o,sources):
    from pqtl_report import workbook
    frames={}
    for f in sorted(out.glob('former_*.csv')):
        a=pd.read_csv(f,low_memory=False)
        frames[f.stem[7:]]=a
    previous=next(iter(sources.values()))['options']
    frames['benchmarks']=references(o.analysis_root,previous['flux_root'])
    if 'coverage' in frames:
        t=frames['coverage']
        seen=set(zip(t.Y,t.cohort))
        missing=[dict(Y=y,cohort=k,status='not_run_or_missing_inputs') for y in sources if y in CVD for k in ['clinical','blood','scan'] if (y,k) not in seen]
        if missing:frames['coverage']=pd.concat([t,pd.DataFrame(missing)],ignore_index=True)
    if 'contrasts' in frames:
        a=frames['contrasts']
        primary=a.primary.astype(str).str.lower().eq('true')
        # Three planned comparisons x three outcomes. Unavailable slots count as p=1.
        for v in [True,False]:
            ii=primary.eq(v)
            p=a.loc[ii,'p'].fillna(1).to_numpy()
            a.loc[ii,'q']=bh(np.r_[p,np.ones(max(0,9-len(p)) if v else 0)])[:len(p)]
        frames['primary']=a[primary].copy()
    if 'matched' in frames:
        t=frames['matched'];t['q']=bh(t.p.fillna(1))
    if 'weights' in frames:
        a=frames['weights']
        b=a.groupby(['Y','cohort','panel','domain','marker']).coefficient.agg(
            selected='size',mean_weight='mean',positive=lambda x:(x>0).sum()).reset_index()
        b['planned']=10*int(previous['stack_folds'])
        b['frequency']=b.selected/b.planned
        b['direction_agreement']=np.maximum(b.positive,b.selected-b.positive)/b.selected
        b['weight_including_zero']=b.mean_weight*b.frequency
        frames['selection']=b.sort_values(['Y','cohort','panel','domain','frequency'],ascending=[True]*4+[False])
    if 'recovery' in frames:
        tab=frames['recovery']
        a=tab.groupby(['Y','cohort','panel','component'])[['n','sse','null_sse','sae','empty_folds']].sum().reset_index()
        a['R2']=1-a.sse/a.null_sse.replace(0,np.nan);a['MAE']=a.sae/a.n
        a['folds']=tab.groupby(['Y','cohort','panel','component']).fold.nunique().values
        a.loc[(a.folds<10)|(a.empty_folds>0),['R2','MAE']]=np.nan
        frames['proxy_quality']=a
    if 'permutation' in frames:
        frames['permutation_mean']=frames['permutation'].groupby(['Y','cohort','model','token']).agg(
            folds=('fold','nunique'),mean_AUC_loss=('auc_loss','mean'),mean_Brier_increase=('brier_increase','mean')).reset_index()
    for k,f in frames.items():f.to_csv(out/('former_'+k+'.csv'),index=False)
    if o.tables_only:return
    guide=dict(
        Protocol='10 outer family folds. Within each, seven folds fit, one tunes, one calibrates, one tests. Blood and clinical start at recruitment. Scan starts at first eligible IDP visit. Estimates are internal.',
        Primary='Three prespecified comparisons per CVD. BH over nine slots, missing slots count as p=1. Other contrasts form one exploratory family. CI conditional on trained predictions and censoring weights.',
        Eligibility='Complete baseline LE8, covariates, disease PGS and requested assays. Objective arms use no questionnaire answers as test features. Selection into these analyses still requires the original answers.',
        Metrics='Positive gain favours model over reference. Positive brier_gain indicates lower prediction error. PPV and recall use the top 10% within stratum, allocating fractional ties.',
        Tail='BMI, LDL or joint BP at train P95 or higher. Unclassified participants remain in all only. Pre-index baseline tail status also defines scan strata. Matched and matched_ranking compare different families of equal total score.',
        Score='M2 is mean plus covariates and disease PGS. M4 has nonlinear component and interaction terms. T_score uses the 8 score tokens, shared covariates and PGS. T_tail adds nonnegative penalties for BMI, LDL, BP and multiple flags.',
        Raw='T_raw4 retains answers and uses raw BMI, non-HDL, HbA1c, SBP/DBP. T_blood replaces answers with an NMR diet and blood/NMR PA, nicotine and sleep proxies. T_plus adds 8 random markers outside YS if available.',
        Attention='U_score and U_full freeze the query and key projections at zero for uniform attention. T_addMRI keeps the blood PA proxy and adds imaging. T_full replaces the PA proxy with MRI and retains direct IDPs.',
        Scan='T_imgPA uses an MRI activity proxy. T_full adds a separate IDP token. T_noBP replaces SBP and DBP with a predicted baseline BP score. T_noPGS omits genetics. T_history adds prior non-target diagnosis counts with two decay rates.',
        Substitution='T_diet, T_pa and T_bp change one T_score item only. MRI agreement concerns earlier LE8 scores, not concurrent measurements. L_blood and L_full are penalised linear controls on the same inputs.',
        Explain='Each marker is screened only in fit families. Frequency uses planned rounds, including missing fits. Permutation measures predictive reliance, not mediation. Correlated inputs can mask each other.',
        Scope='Do not compare across benchmark rows as if paired. PGS overlap may remain. A five-year score ranked at ten years is not a ten-year probability.')
    book={'Guide':pd.DataFrame(dict(item=list(guide),description=list(guide.values())))}
    for k in ['coverage','scan_flow','primary','contrasts','metrics','matched','matched_ranking','proxy_quality',
              'selection','permutation_mean','benchmarks','folds','training','paired_folds','IDPs','thresholds','scan_dictionary']:
        if k in frames and len(frames[k]):book[k]=frames[k]
    workbook(out/'Former.xlsx',book)
    src=Path(__file__).resolve().parents[1]/'ref/LE8_Former.svg'
    if src.is_file():shutil.copyfile(src,out/'LE8_Former.svg')
    draw(out,frames)
    p=out/'index.html'
    if p.exists():
        a=p.read_text()
        link='<h2>LE8-Former</h2><a href="Former.xlsx">Paired validation and benchmark inventory</a>'
        for k in ('LE8_Former','Fig6_Former'):
            if (out/(k+'.svg')).is_file():link+='<p><img src="'+k+'.svg"></p>'
        if 'primary' in frames:link+=frames['primary'][['Y','cohort','model','reference','gain','lower','upper','q']].round(5).to_html(index=False)
        p.write_text(a.replace('</h1>','</h1>'+link,1))

def draw(out,frames):
    import matplotlib
    matplotlib.use('Agg')
    from matplotlib import pyplot as plt
    if 'contrasts' not in frames:return
    a=frames['contrasts']
    view=[('clinical','T_score','M4','Transformer vs M4'),('clinical','T_tail','T_score','Add P95 penalty'),
          ('blood','T_blood','T_raw4','Replace behaviours'),('scan','T_full','T_blood','Add MRI'),
          ('scan','T_noBP','T_full','Replace measured BP'),('scan','T_full','T_noPGS','Add PGS')]
    labels={'all':'All','P95':'P95','non_extreme':'Other'}
    ys=[y for y in CVD if y in set(a.Y)]
    if not ys:return
    fig,axes=plt.subplots(1,len(ys),figsize=(2+len(ys)*3.35,4.3),squeeze=False,layout='constrained')
    scale=max(.002,min(.05,a.gain.abs().quantile(.95)))
    for j,y in enumerate(ys):
        ax=axes[0,j]
        for r,(k,m,b,label) in enumerate(view):
            for col,key in enumerate(labels):
                hit=a[(a.cohort==k)&(a.Y==y)&(a.stratum==key)&(a.model==m)&(a.reference==b)]
                if hit.empty:
                    ax.text(col,r,'·',ha='center',va='center');continue
                v=hit.iloc[0]
                color=plt.cm.BrBG(.5+.34*np.clip(v.gain/scale,-1,1))
                ax.scatter(col,r,s=1680,c=[color],marker='s',lw=.8,edgecolors='black' if v.q<.05 else 'none')
                ax.text(col,r,('%+.1f'%(1000*v.gain)),ha='center',va='center',fontsize=8,color='black')
        ax.set(xticks=range(3),xticklabels=list(labels.values()),yticks=range(len(view)),yticklabels=[v[3] for v in view] if j==0 else [],
               ylim=(len(view)-.45,-.55),xlim=(-.52,2.52),title=CVD[y])
        ax.tick_params(length=0)
        for spine in ax.spines.values():spine.set_visible(False)
    fig.suptitle('Paired change in AUROC × 1,000    /    outlined cells: adjusted q < 0.05',fontsize=10)
    for suffix in ['pdf','svg','png']:fig.savefig(out/('Fig6_Former.'+suffix),dpi=240,bbox_inches='tight')
    plt.close(fig)
