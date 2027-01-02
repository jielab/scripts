"""CVD-only secondary analyses prompted by the preceding internal YGB evaluation."""
import numpy as np
import pandas as pd
from scipy.stats import norm
from predict import curve,fit_risk
from metrics import bh
from tails import ratio

CVD={'cvd_cad':'CAD','cvd_afib':'AF','stroke_i':'Ischaemic stroke'}
def bp_scale(d,u,out):
    """Is BP by PGS excess risk larger than expected from a main-effects logistic model?
    No interaction-augmented predictor competes in this diagnostic.
    """
    fit=d.role.eq('fit').to_numpy()
    test=d.role.eq('test').to_numpy()
    g=u['own'];x=u['x'];cut=np.quantile(g[fit],[.2,.8])
    if cut[0]>=cut[1]:return
    # Use flexible marginal terms for the genetic and component effects.
    A=np.column_stack([u['c'],curve(x),g,np.maximum(g[:,None]-np.array([-1,0,1]),0)])
    ref,meta,_=fit_risk(d,A)
    ref=ref[test]
    w=d.w.to_numpy()[test];y=d.case.to_numpy()[test]
    family=pd.factorize(d.group[test])[0]
    score=d['bp.pts'].to_numpy()[test]
    bp=np.where(score==0,2,np.where(score<=50,1,0))
    genetic=np.digitize(g[test],cut)
    rows=[];effects=[];cells={}
    for b,name in enumerate(('above_50','1_to_50','zero')):
        for j,level in enumerate(('lower_20','middle_60','upper_20')):
            ix=(bp==b)&(genetic==j)
            obs,p=ratio(y,w*ix);expected,q=ratio(ref,w*ix)
            n1=len(np.unique(family[ix&(y>0)&(w>0)]))
            n0=len(np.unique(family[ix&(y==0)&(w>0)]))
            cells[b,j]=(obs,expected,p,q,min(n1,n0)>=10)
            rows.append(dict(BP=name,PGS=level,lower_cut=cut[0],upper_cut=cut[1],N=ix.sum(),
                     events=y[ix].sum(),observed=obs,additive_logit=expected,residual=obs-expected,
                     supported=cells[b,j][-1],calibration=meta['calibration']))
    for b in (1,2):
        selected=[cells[b,2],cells[0,2],cells[b,0],cells[0,0]]
        obs,expected,p,q,supported=zip(*selected)
        contrast=np.array([1.,-1.,-1.,1.])
        for label,points,phi in [('observed',obs,p),('expected_on_logit_null',expected,q),
                                 ('residual',np.subtract(obs,expected),np.subtract(p,q))]:
            change=contrast@points
            se=np.linalg.norm(np.bincount(family,weights=contrast@np.asarray(phi)))
            ok=all(supported) and np.isfinite(change) and se>0
            effects.append(dict(BP='zero' if b==2 else '1_to_50',quantity=label,post_hoc=True,
               high_PGS_RD=points[0]-points[1],low_PGS_RD=points[2]-points[3],
               difference=change,se=se if ok else np.nan,lower=change-1.96*se if ok else np.nan,
               upper=change+1.96*se if ok else np.nan,status='ok' if ok else 'sparse',
               p=2*norm.sf(abs(change/se)) if ok and label=='residual' else np.nan))
    pd.DataFrame(rows).to_csv(out/'cvd_BP_cells.csv',index=False)
    pd.DataFrame(effects).to_csv(out/'cvd_BP_scale.csv',index=False)

def export(out,tables_only):
    from pqtl_report import workbook
    order=list(CVD)
    def read(key):
        f=out/(key+'.csv')
        if not f.exists():return pd.DataFrame()
        a=pd.read_csv(f,low_memory=False)
        return a[a.Y.isin(order)].sort_values('Y',key=lambda x:x.map(order.index) if x.isin(order).all() else x,kind='stable')
    results={}
    for key in ('four_models','four_contrasts','four_blocks','interaction_screen','cvd_BP_cells','cvd_BP_scale',
                'tail_matches','tail_ranking','tail_contrasts','tail_budget','tail_followup','tail_followup_penalty',
                'tail_followup_budget','biom_status','biom_inputs','biom_recovery','biom_contrasts','biom_replace_one','biom_signature','biom_selection','biom_pa',
                'standard_status','standard_contrasts','standard_recovery','standard_replace_one','standard_signature',
                'standard_pa','standard_probes','biom_probes','cvclinical_contrasts','cvstandard_contrasts','cvcommon_contrasts',
                'cvclinical_coverage','cvstandard_coverage','cvcommon_coverage'):
        a=read(key)
        if a.empty:continue
        if key=='interaction_screen':a=a[a.term.isin(['bp*G','bp*G[joint]','bmi*G','hba1c*G','smoke*G[joint]'])]
        if key=='cvd_BP_scale':
            mask=a.quantity.eq('residual')
            a.loc[mask,'q_residual']=bh(a.loc[mask,'p'].fillna(1))
            a.to_csv(out/(key+'.csv'),index=False)
        if len(a):results[key]=a
    if not results:return
    guide=[
      ('Cohorts','standard includes all eligible nicotine-based participants with blood assays. biom and cvcommon also require a known alcohol score. Compare arms within a single cohort. No proteomic input is required.'),
      ('Predictions','cvclinical, cvstandard and cvcommon rotate held-out families ten times. Other tables use the original fixed split. Conditional inference in both designs. The two estimates are correlated.'),
      ('PA probes','Exploratory activity assays, single markers, omission, add-back, raw physiological adjustment and removal of vitamin D or inflammatory markers. Read risk and behavioural recovery separately.'),
      ('Population','CAD, atrial fibrillation and ischaemic stroke. All other traits are checks only. See analysis_coverage.csv before interpreting absent results.'),
      ('Score','Only M1 to M4 are primary designs. Compare M3 to M1 and M4 to M2. Sequential changes in four_blocks are order-dependent secondary contrasts.'),
      ('BP and genetics','Exploratory after the previous YGB screen. Stratify by BP points and disease PGS quintiles derived in training. Blood pressure points above 50 and the lowest PGS quintile form the reference cell.'),
      ('Scale','High versus low quintile difference in absolute risk differences, versus that expected in the same individuals under calibrated nonlinear main-effects logistic regression. Raw group differences may reflect covariate composition. The residual is a diagnostic for model misfit, not causal interaction.'),
      ('Inference','Intervals conditional on fitted functions use a family sandwich. Require 10 event and 10 non-event families per cell. BH across residual rows. Main table q values retain their original testing families.'),
      ('Tail','See twin rates, discordant counts and conditional pair ranking. The follow-up tables test zero BMI and BP scores against neither zero and the continuous upper tail of systolic BP. The year-2 landmark repeats matching among event-free participants, to the same horizon.'),
      ('Substitution','Look for held-out recovery of each behaviour, conditional information beyond physiology and matched outcome improvement. Alcohol and nicotine definitions are kept separate. Check the sensitivity to excluding lipoproteins.'),
      ('Scope','Internal estimates. Prior use of YGB test data and possible PGS overlap require independent validation. See Four, Tail and Biom for details.')]
    if not tables_only:workbook(out/'CVD.xlsx',{'Guide':pd.DataFrame(guide,columns=['Question','Analysis']),**results})
    summary=[]
    for y,label in CVD.items():
        rec={'Y':y,'outcome':label}
        def get(key,**filters):
            if key not in results:return {}
            df=results[key]
            for col,val in dict(Y=y,**filters).items():df=df[df[col]==val]
            return df.iloc[0].to_dict() if len(df)==1 else {}
        for k in ['M1','M2','M3','M4']:rec[k]=get('four_models',model=k).get('AUC')
        for k,r in [('M3','M1'),('M4','M2')]:
            a=get('four_contrasts',model=k,reference=r)
            for f in ('gain','lower','upper'):rec[k+'_'+r+'_'+f]=a.get(f)
        a=get('tail_matches',scope='masked',rule='Any_of_3',percentile=95)
        for f in ('pairs','flag_only','reference_only','RR','risk_difference','highlight'):rec['masked_'+f]=a.get(f)
        for cohort,name,tag in [('standard','standard','nicotine'),('biom','common','alcohol'),('biom','common_nicotine','nicotine')]:
            rec[name+'_test_n']=get(cohort+'_status').get('n_test')
            for g in (True,False):
                row=get(cohort+'_contrasts',model=tag+'_combined',reference=tag+'_questionnaire',PGS=g)
                for col in ('gain','lower','upper','q_across_requested'):rec[name+('_PGS_' if g else '_noPGS_')+col]=row.get(col)
        for prefix,tag in [('cvstandard','nicotine'),('cvcommon','alcohol')]:
            for target in (tag+'_combined','replace_pa'):
                row=get(prefix+'_contrasts',model=target,reference=tag+'_questionnaire',mode='with_PGS')
                for col in ('gain','q_across_requested','positive_folds'):rec[prefix+'_'+target+'_'+col]=row.get(col)
        if rec['M1'] is not None:summary.append(rec)
    if summary:pd.DataFrame(summary).to_csv(out/'CVD.csv',index=False)
