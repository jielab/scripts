"""Results for fixed clinical flags, never selected on event yield."""
from pathlib import Path
import pandas as pd
import numpy as np

GUIDE=[
('P95_summary','One row per P95 definition. Percentages are on a 0 to 100 scale in this sheet only. n and events require both high measurement and mean LE8 at or above the FIT average. Matched p and q refer to the paired risk difference.'),
('P95','Main rows use FIT thresholds and the FIT mean of the eight unweighted scores. At or above includes ties. P99 is sensitivity. Test-mean rows descriptive only.'),
('Input','BMI in kg/m², direct LDL-C bb_LDL in mmol/L, SBP and DBP in mmHg. Non-HDL and HbA1c are separate sensitivity analyses. No LDL imputation or replacement of the lipid score.'),
('BP','Maximum of two empirical FIT mid-ranks, then the percentile of that maximum in FIT participants with both readings. SBP and DBP also analysed separately.'),
('Composite','Any or at least two among BMI, LDL-C and joint BP. Requires all three. These groups need not cover 5%. Thresholds are not diagnostic.'),
('Numerator','tail_n is everyone above the measurement cutoff. n is the subset also at or above the LE8 mean. share_at_or_above_mean = n / tail_n. risk and events refer to n.'),
('References','vs_population is the risk ratio vs all test participants, vs_eligible vs all with valid measurements, vs_peer vs eligible others also at or above the LE8 mean. Log ratio CIs account for overlap.'),
('OE','Observed / predicted risk on the same weighted subset. M1 mean, M2 mean + covariates, M3 also PGS, M6 adjusted selected model. Risk difference and p compare with peers.'),
('masked_pairs','Same subset compared with eligible non-tail participants matched on exact LE8 sum, age band, sex and PGS band. Each contrast is matched separately.'),
('Missing','No valid cutoff if fewer than 100 valid fit values. Missing input is flagged explicitly. bb_LDL_tail models use the conventional non-HDL score as the corresponding LE8 component.'),
('Population','Complete-case incident cohort only. Rates use the main horizon, death policy and fit-derived censoring weights.'),
('Scope','test is primary. full_descriptive contains test families and is not independent validation. No fit-derived percentile rules on full.'),
('Flag','Each of eight zero scores plus joint flags. _p01 and _p05 use lower score quantiles. _tail01 and _tail05 use raw high tails for BMI, SBP, DBP, non-HDL, HbA1c and long sleep, low for PA and short sleep. All ties kept. FIT only. Overlapping flags are not independent.'),
('Joint flag','mean_lt50_highPGS means LE8 <50 and own score at or above the fit-set 80th percentile. Cutoff column gives standardized PGS.'),
('PPV','IPCW risk among flagged participants. Event fraction is raw count divided by all flagged, including early censoring. Recall is the weighted fraction of events captured.'),
('Lift','PPV divided by marginal risk on the valid sample. RR compares with all other eligible individuals. Coverage is an unweighted fraction.'),
('Sparse','Point estimates and counts are descriptive. CI requires >=30 individuals, >=20 families and >=5 distinct families in each observed outcome group.'),
('Inference','95% cluster influence intervals on logit scale for PPV and recall and identity for differences. Conditional on learned models, strata and alert sets.'),
('Multiplicity','BH within each file across requested diseases and planned tests. Unestimable rows count in denominator. Full descriptive rows excluded.'),
('Equal budget','Compare each flag with the same number selected by M3 and M6. Random boundary ties represented by fractional weights. Difference is rule minus model.'),
('Net benefit','Difference per 1000 at illustrative thresholds 5%, 10%, 20%. No treatment recommendation. Increment comparisons use new minus base.'),
('Matched peers','Outcome-blind 1:1 greedy matching, without replacement, one person per family per contrast. Neither genetic twins nor a causal contrast.'),
('Matching','Sex, 5-year age, own PGS bands at -1,0,1 SD. Within cells minimize age gap/5 + absolute standardized PGS gap. Same_total also fixes exact total.'),
('Reference','Single criteria use unflagged peers. Two or three zeros use none. Joint zero BMI and BP use both nonzero. same_score_category fixes the target component score and a 5-point band of the other seven for raw tails.'),
('Other seven','other7_band matches 5-point bins of the other seven mean. exact7 fixes each. other7 table uses mean <60, 60 to <80, >=80.'),
('Counts','Matched cells use only pairs with two known outcomes. exact_p is the unweighted McNemar binomial test. Paired IPCW risk uses all pairs with marginal weights.'),
('rule_only','A single IPCW event risk learned among flagged FIT participants. No recalibration on test. Blank if FIT support is inadequate.'),
('Increment','Separate checks, never candidates for M1–M6. Single-component models include that score, C and own PGS. Count uses zero count, 2+ flag, C and PGS. Profile uses C, own PGS and all eight flexible component scores.'),
('Assays','YS modules fitted on family codes 0–299. Assay regressions fit codes 300–599, recalibrate 700–799 and test >=800. Clinical-only regressions use fit 0–599. Each contrast shares participants.'),
('Loss','Brier gain = normalized weighted loss before minus after. Higher is better. Missing or nonsignificant gains do not demonstrate sufficiency.'),
('Audit','Clinical labels are descriptive. Never deploy an automatic veto from these results. Consult omics_status if a layer is unavailable.')]
def overview(t):
    # Enforce a one-to-one join. Never combine case counts across overlapping tails.
    first={'cvd_cad':0,'cvd_afib':1,'stroke_i':2}
    rank={v:i for i,v in enumerate(['BMI','LDL','BP','SBP','DBP','nonHDL','HbA1c','Any_of_3','At_least_2'])}
    pairs=t['masked_pairs'].query("percentile==95")[['Y','measure','pairs','known_pairs','flag_only','reference_only','flag_risk','reference_risk','q_across_requested']]
    a=t['P95'].merge(pairs,on=['Y','measure'],how='left',suffixes=('','_matched'),validate='one_to_one')
    a=a.assign(yr=a.Y.map(first).fillna(3),idx=a.measure.map(rank)).sort_values(['yr','Y','idx'])
    z=a[['Y','measure','threshold','unit','LE8_mean','tail_n','n','events']].copy()
    z['At or above mean (%)']=100*a.share_at_or_above_mean
    for k,c in [('Group risk','risk'),('Population','population_risk'),('Other above mean','peer_risk')]:
        z[k+' (%)']=100*a[c]
    for f in ['vs_population','vs_population_lo','vs_population_hi','OE_M1','OE_M3','OE_M6','pairs','known_pairs','flag_only','reference_only','q_across_requested_matched','status']:
        if f in a:z[f]=a[f]
    return z.round(4)
def export(out,tables):
    if not (out/'tail_rates.csv').is_file():return
    t={k:pd.read_csv(out/f'tail_{k}.csv') for k in ('rates','budget','twins','other7','increment')}
    if (out/'tail_masked.csv').exists():
        t.update({k:pd.read_csv(out/f'tail_{k}.csv') for k in ['masked','masked_pairs']})
        t['P95']=t['masked'].query("percentile==95 and mean_source=='fit'")
        t['P95'].to_csv(out/'tail_P95.csv',index=False)
    d=t['rates'].query("scope=='test' and rule=='two_zero'")
    d.to_csv(out/'tail_two_zero.csv',index=False)
    if tables:return
    from pqtl_report import workbook
    workbook(out/'Tail.xlsx',{'Guide':pd.DataFrame(GUIDE,columns=['Item','Interpretation']),**({'P95_summary':overview(t),'P95':t['P95']} if 'P95' in t else {}),'two_zero':d,**t})
    import matplotlib.pyplot as plt
    from matplotlib import font_manager
    y='cvd_cad' if 'cvd_cad' in set(d.Y) else d.Y.iloc[0]
    if 'P95' in t:mask_plot(out,t,y)
    order=[x+'_zero' for x in 'diet pa smoke sleep bmi nonhdl hba1c bp'.split()]+['two_zero','three_zero']
    a=t['rates'].query("Y==@y and scope=='test'").set_index('rule').reindex(order)
    b=t['budget'].query('Y==@y').pivot(index='rule',columns='model',values='PPV_model').reindex(order)
    x=np.arange(len(a));labels=['Diet','PA','Nicotine','Sleep','BMI','Lipids','Glucose','BP','≥2','≥3']
    with plt.rc_context({'font.family':'DejaVu Sans','font.size':8,'pdf.fonttype':42,'svg.fonttype':'none','axes.spines.top':False,'axes.spines.right':False}):
        f,ax=plt.subplots(2,1,figsize=(7,5.2),layout='constrained')
        for j,(col,title) in enumerate([('coverage','Participants'),('recall','Events captured')]):
            ax[0].bar(x+(j-.5)*.37,a[col]*100,.35,color=['#67B9BA','#7569BB'][j],label=title)
        ax[0].set_title('a   Fraction of the cohort and fraction of events',loc='left',weight='bold')
        for j,(v,k) in enumerate([(a.PPV,'Flag'),(b.M3,'Top M3'),(b.M6,'Top M6')]):
            ax[1].bar(x+(j-1)*.26,v*100,.235,label=k,color=['#EF8855','#66ABA6','#7765AC'][j])
        ax[1].set_title('b   Risk at the same number of alerts',loc='left',weight='bold')
        for i,axes in enumerate(ax):
            axes.set_xticks(x,labels);axes.set_ylabel(['Share (%)','IPCW risk (%)'][i])
            axes.set_ylim(0,max(1,axes.get_ylim()[1])*1.23);axes.legend(loc='upper right',ncol=3,frameon=False)
        f.suptitle(y+'    /    Individual and combined zero scores',fontsize=10)
        f.supxlabel('Blank bars include missing estimates. See Tail.xlsx for event counts and uncertainty.',fontsize=7.5)
        for ext in ['pdf','svg','png']:f.savefig(out/('Fig_Tail.'+ext),dpi=420)
        plt.close(f)
def index(out):
    if not (out/'Tail.xlsx').is_file():return
    val=lambda x:f'{100*x:.2f}%' if pd.notna(x) else 'unavailable'
    notes=['## Tail assessment','At least two components scoring zero, held-out estimates. See Tail.xlsx for matching, sparse cells, model checks and uncertainty.']
    for r in pd.read_csv(out/'tail_two_zero.csv').itertuples():
        notes.append(f'- {r.Y} | {r.events} events in {r.n} flagged. Coverage {val(r.coverage)}, risk {val(r.PPV)}, recall {val(r.recall)} ({r.status}).')
    if (out/'tail_P95.csv').exists():
        notes+=['','## Upper tails with LE8 at or above its fit mean','Held-out group compared with all test participants. See masked_pairs for the matched contrast.']
        for r in pd.read_csv(out/'tail_P95.csv').query("measure in ['BMI','LDL','BP','SBP','DBP']").itertuples():
            rr=f'{r.vs_population:.2f}' if pd.notna(r.vs_population) else 'unavailable'
            notes.append(f'- {r.Y} | {r.measure} | {r.n}/{r.tail_n} ({val(r.share_at_or_above_mean)}) at or above mean LE8. Risk {val(r.risk)} vs {val(r.population_risk)}, ratio {rr} ({r.status}).')
    with (out/'Results.md').open('a') as f:f.write('\n'+'\n'.join(notes)+'\n')
    html=out/'index.html'
    section='<h2>Tail assessment</h2><a href="Tail.xlsx">Tail.xlsx</a> · <a href="Fig_Tail.pdf">PDF</a><img src="Fig_Tail.svg">'
    if (out/'Fig_Tail_P95.pdf').exists():
        section='<h2>Upper tails and LE8</h2><a href="tail_P95.csv">P95 results</a> · <a href="Fig_Tail_P95.pdf">PDF</a><img src="Fig_Tail_P95.svg">'+section
    html.write_text(html.read_text().replace('</h1>','</h1>'+section,1))

def mask_plot(out,t,y):
    import matplotlib.pyplot as plt
    z=t['masked'].query("Y==@y and percentile==95 and mean_source=='fit'").set_index('measure')
    z=z.reindex(['BMI','LDL','BP','SBP','DBP','nonHDL','HbA1c','Any_of_3','At_least_2'])
    lab=['BMI','LDL-C','BP','SBP','DBP','Non-HDL','HbA1c','Any of 3','≥2 of 3']
    with plt.rc_context({'font.family':'DejaVu Sans','font.size':8,'pdf.fonttype':42,'svg.fonttype':'none','axes.spines.top':False,'axes.spines.right':False}):
        f=plt.figure(figsize=(7.6,5.7),layout='constrained')
        grid=f.add_gridspec(2,1,height_ratios=[1,1.28])
        top=grid[0].subgridspec(1,3)
        for j,key in enumerate(['BMI','LDL','BP']):
            ax=f.add_subplot(top[j]);r=z.loc[key]
            if r.tail_n>0:
                part=r.share_at_or_above_mean
                ax.pie([part,1-part],colors=['#079F90','#e6ebf3'],startangle=90,counterclock=False,
                       wedgeprops={'width':.33,'edgecolor':'white'})
                ax.text(0,0,f'{part:.1%}',ha='center',va='center',weight='bold',fontsize=11)
                ax.text(0,-1.18,f'{r.n:,.0f} / {r.tail_n:,.0f}',ha='center')
            else:ax.text(.5,.5,'No eligible tail',transform=ax.transAxes,ha='center')
            ax.set_title(lab[j],weight='bold');ax.axis('off')
        ax=f.add_subplot(grid[1])
        x=np.arange(len(z))
        for j,(k,name,c) in enumerate([('risk','High measurement','#e27544'),('peer_risk','Others','#7471bc'),('predicted_M1','Mean model in high group','#45a6b8')]):
            ax.bar(x+(j-1)*.26,100*z[k],.245,color=c,label=name)
        ax.set_xticks(x,lab);ax.set_ylabel('IPCW risk (%)')
        ax.set_ylim(0,max(1,ax.get_ylim()[1])*1.23);ax.legend(frameon=False,ncol=3,loc='upper right')
        ax.set_title('b   Risk among participants with LE8 at or above the fit mean',loc='left',weight='bold')
        f.suptitle(f'a   LE8 at or above the fit mean in each upper tail   /   {y}   /   {z.horizon.dropna().iloc[0]:g} years',fontsize=10,weight='bold')
        f.supxlabel('P95 from fit families. The three measures are BMI, LDL-C and joint BP. See Tail.xlsx for counts and intervals.',fontsize=7.5)
        for ext in ['pdf','svg','png']:f.savefig(out/('Fig_Tail_P95.'+ext),dpi=400)
        plt.close(f)
