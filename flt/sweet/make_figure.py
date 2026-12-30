from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib as mpl;mpl.use("Agg")
import matplotlib.pyplot as plt
import argparse
ap=argparse.ArgumentParser(description="Build the focal source tables and Figure 1 from extracted workbook rows.")
ap.add_argument("rows",type=Path);ap.add_argument("bounds",type=Path);ap.add_argument("dest",type=Path)
args=ap.parse_args();out=args.dest/"source";out.mkdir(exist_ok=True,parents=True)
r=lambda n:pd.read_csv(args.rows/("S%02d.csv"%n),low_memory=False)
screen=r(1);ids=['G738','G855'];source=screen[screen.food.isin(ids)]
allfoods=['G740','G741','G857','G858','G853','G755','G763','G854','G706','G752','G801']
d=screen[screen.food.isin(ids+allfoods)][['food','food_label','rg','rg_se','rg_q','reverse_b','reverse_se','reverse_q','reverse_nsnp','ea2_b','ea2_se','ea2_q','ea2_n_iv','observational_b','observational_n']]
d.to_csv(out/'genetic_screen_original_direction.csv',index=False)
r(3).to_csv(out/'observed_original_direction.csv',index=False)
r(15).dropna(axis=1,how='all').to_csv(out/'sample_overlap_original_direction.csv',index=False)
b=pd.read_csv(args.bounds);b.to_csv(out/'component_contrasts.csv',index=False)
m=r(9)[['pair_food','field_id','family','label','N','beta_standardized','SE_standardized','P','FDR_exposure_all']].copy()
m['beta_unsweetened']=-m.beta_standardized;m.to_csv(out/'marginal_MRI.csv',index=False)
loc=r(13);loc=loc[(loc.shared_lead=='rs1620977') & loc.comparison.str.endswith('edu',na=False)]
loc.to_csv(out/'regional_colocalization.csv',index=False)
s=r(12);s=s[s.source.str.endswith('matched.tsv')].copy();sm=[]
for id in ids:
 g=s[s.pair_food==id];cols=['pair_food','Tissue','Gene','probeID','both_bonferroni_pass','p_SMR_edu','p_HEIDI_edu','p_Bonferroni_edu']
 for tag in ('p_SMR','p_HEIDI','p_Bonferroni'):g=g.assign(**{tag+'_food':g[tag+'_'+id]})
 sm.append(g[cols+['p_SMR_food','p_HEIDI_food','p_Bonferroni_food']])
pd.concat(sm).to_csv(out/'matched_SMR.csv',index=False)
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'axes.spines.left':False})
blue='#205d75';ochre='#af5733'
fig,ax=plt.subplots(1,2,figsize=(9.2,3.8),layout='constrained',gridspec_kw={'width_ratios':[1,1.05]})
for a in ax:a.axvline(0,color='#777',lw=.7);a.grid(axis='x',alpha=.13);a.tick_params(axis='y',length=0)
labs=['Coffee without sugar','Coffee with sugar','Tea without sugar','Tea with sugar','Coffee contrast','Tea contrast']
for i,k in enumerate(['G741','G740','G858','G857']+ids):
 w=d[d.food==k].iloc[0]; x=(-1 if k in ids else 1)*w.rg
 ax[0].errorbar(x,5-i,xerr=1.96*w.rg_se,fmt='o',color=blue if k in ['G741','G740','G738'] else ochre,capsize=3)
ax[0].set(yticks=range(6),yticklabels=labs[::-1],xlabel='Genetic correlation with education',xlim=(-.4,.50),ylim=(-.5,5.5))
ax[0].set_title('a   Sugar and the direction of association',loc='left',weight='bold',size=10.5)
for i,row in enumerate(b.itertuples()):
 y=3-i
 ax[1].errorbar(row.delta,y,xerr=1.959964*row.max_se,fmt='o',color=blue if row.trait1==ids[0] else ochre,capsize=3)
ax[1].set(yticks=[3,2,1,0],yticklabels=['Coffee · LDSC','Coffee · HDL','Tea · LDSC','Tea · HDL'],xlabel='Difference in genetic correlation (NonCog − Cog)',xlim=(-.055,.4),ylim=(-.5,3.5))
ax[1].set_title('b   Education components',loc='left',weight='bold',size=10.5)
for ext in ['png','pdf']:fig.savefig(args.dest/("Figure1."+ext),dpi=300,bbox_inches='tight')
plt.close(fig)
