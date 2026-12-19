"""Publication figure registry and sensitivity figures."""
import textwrap
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from results import DRINK
from plates import LEGENDS as PLATE_LEGENDS, RENDER, render

OTHER_LEGENDS={
'S1':('Food-liking traits in the education screen','Each point represents one food trait, sorted by its genetic correlation with education. Colours identify coffee and tea contrasts. This panel retains the original GWAS coding (sweetened minus unsweetened).'),
'S2':('Sweet and bitter products in the education screen','LDSC genetic correlations and 95% intervals for selected contextual traits, on the original individual-item scales. Selection was exploratory.'),
'S4':('Agreement across estimators of genetic correlation','LDSC and HDL estimates with 95% Wald intervals, aligned to higher liking for the unsweetened preparation.'),
}

LEGENDS={k:(PLATE_LEGENDS if k in PLATE_LEGENDS else OTHER_LEGENDS)[k]
         for k in [*map(str,range(1,6)), *(f'S{i}' for i in range(1,10))]}

def figure_keys(t):
    m=t["smr"]
    x=t["expr_coloc"]
    have_blood=(not m.empty and not x.empty and
                {"Tissue","pair_food","p_Bonferroni_G738","p_Bonferroni_G855","p_Bonferroni_edu","Gene"}<=set(m) and
                {"comparison","tissue","status","PP_H4","PP_H3"}<=set(x) and
                {"G738","G855"}<=set(m.loc[m.Tissue.isin(["eQTLGen","Whole_Blood"]),"pair_food"]) and
                (x.tissue.eq("eQTLGen") & x.status.eq("ok")).any())
    return [k for k in LEGENDS if (k!='S6' or have_blood) and (k!='S8'  or 'regional_tracks' in t) and (k!='S9' or 'fill_counts' in t)]

C=['#166a76','#a24f3d']; GREY='#6b7277'
def bars(ax,labels,x,se=None,colors=None):
    y=np.arange(len(labels))[::-1];ax.axvline(0,color='#9a9b9e',lw=.7)
    for i,(yy,v) in enumerate(zip(y,x)):
        if np.isfinite(v):
            ax.errorbar(v,yy,xerr=1.96*se[i] if se is not None else None,fmt='o',ms=5,capsize=2.5,color=(colors or [C[0]]*len(y))[i])
    ax.set_yticks(y,labels);ax.set_ylim(-.7,len(y)-.3);ax.grid(axis='x',alpha=.15)
def draw(k,t,out):
    if k in RENDER:
        return render(k,t,out)
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
    fig,a=plt.subplots(figsize=(7.3,3.5),layout='constrained')
    if k=='S1':
        d=t['screen'].dropna(subset=['rg']).sort_values('rg').reset_index(drop=True);a.scatter(d.index,d.rg,s=10,color='#aab6ba')
        for i,(f,name) in enumerate(DRINK.items()):
            q=d[d.food==f];a.scatter(q.index,q.rg,s=38,color=C[i],label=name)
        a.axhline(0,color=GREY,lw=.7);a.legend(frameon=False);a.set(xlabel='Food traits, ranked by genetic correlation',ylabel='Genetic correlation')
    elif k=='S2':
        d=t['screen'][t['screen'].food.isin(['G853','G755','G763','G854','G706','G752','G801'])].sort_values('rg')
        bars(a,[textwrap.fill(str(x),33) for x in d.food_label],list(d.rg),list(d.rg_se));a.set_xlabel('Genetic correlation with educational attainment')
    elif k=='S4':
        d=t['ldsc_hdl'];bars(a,[DRINK[r.trait1]+' · '+r.method.upper() for r in d.itertuples()],list(-d.rg),list(d.rg_se),[C[0] if x=='G738' else C[1] for x in d.trait1]);a.set_xlabel('Genetic correlation')
    for ext in ('png','pdf'):fig.savefig(out/f'Figure{k}.{ext}',dpi=260)
    plt.close(fig)
