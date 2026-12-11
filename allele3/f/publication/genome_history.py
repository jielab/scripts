"""Reproduce the genome and population-history figures from published paper tables."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import norm
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

COHORTS = ['gnomad','allofus']
NAMES = ['gnomAD','All of Us']
COLORS = ['#245781','#c06b36']
FAMILIES = ['ERV1','ERVK','ERVL','ERVL-MaLR']
REGIONS = ['C','E','N','SE','SW']


def render(root, out):
    def read(name):
        return pd.read_table(root/(name+'.tsv'))
    def axis(ax,letter,title):
        ax.set_title(letter+'   '+title,loc='left',fontweight='bold',fontsize=10,pad=11)
        ax.spines[['top','right']].set_visible(False)
        ax.tick_params(labelsize=8)
    def save(fig,name,tables):
        for ext in ('png','pdf'):
            fig.savefig(out/(name+'.'+ext),dpi=360,bbox_inches='tight',pad_inches=.12)
        plt.close(fig)
        with pd.ExcelWriter(out/(name+'.out.xlsx')) as w:
            for sheet,frame in tables.items():
                frame.to_excel(w,sheet_name=sheet,index=False)
    def interval(ax,x,y,lo,hi,col,marker='o'):
        ax.errorbar(x,y,xerr=[np.asarray(x)-lo,hi-np.asarray(x)],fmt=marker,ms=4,capsize=2,color=col,lw=1.25)
    out.mkdir(parents=True,exist_ok=True)
    plt.rcParams.update({'font.size':8,'font.family':'DejaVu Sans','axes.edgecolor':'#82909a','pdf.fonttype':42})
    counts=read('T1b_base_evidence').query("population=='ALL'").set_index('target').loc[COHORTS]
    shared=read('T8_matched_cohort_enrichment').query("population=='ALL' and outcome=='multi_ALT' and sensitivity=='exclude_mask' and region in @FAMILIES")
    ends=read('T6c_boundary_validation').query("validation_threshold==5").copy()
    ranks=read('T8b_matched_alt_similarity').query("population=='ALL' and sensitivity=='exclude_mask' and metric=='normalized_weak_pair_distance_minus_other_pairs' and scale in ['PHRED','SPLICE']")
    fig,axs=plt.subplots(2,2,figsize=(8.3,6.0),layout='constrained')
    a,b,c,d=axs.ravel()
    axis(a,'a','Nucleotides reported at each site')
    x=np.arange(3)
    for j,(tar,name,col) in enumerate(zip(COHORTS,NAMES,COLORS)):
        vals=counts.loc[tar,['one_observed_alt_sites','two_observed_alt_sites','three_observed_alt_sites']].to_numpy(dtype=float)/1e6
        a.bar(x+(j-.5)*.34,vals,.32,color=col,label=name)
    a.set_yscale('log');a.set_ylim(.75,1700);a.set_ylabel('Sites (millions, log scale)');a.set_xticks(x,['One ALT','Two ALTs','Three ALTs']);a.legend(frameon=False)
    axis(b,'b','Repeat families on shared sites')
    for j,(tar,name,col) in enumerate(zip(COHORTS,NAMES,COLORS)):
        z=shared[shared.target==tar].set_index('region').loc[FAMILIES]
        interval(b,z.oe,np.arange(4)+(j-.5)*.23,z.ci_low,z.ci_high,col,['o','s'][j])
    b.axvline(1,color='.66',ls='--',lw=1);b.set_yticks(range(4),FAMILIES);b.invert_yaxis();b.set_xlabel('Observed / expected multi-ALT sites')
    axis(c,'c','Enrichment inside annotated repeat ends')
    for i,r in enumerate(ends.itertuples()):
        interval(c,[r.validation_local_ratio],[i],np.array([r.validation_ci_low]),np.array([r.validation_ci_high]),'#336c69')
    c.set_yticks(range(4),[r.family+' '+r.boundary.replace('p','′') for r in ends.itertuples()]);c.invert_yaxis();c.axvline(1,color='.66',ls='--',lw=1);c.set_xlabel('Window / flank O/E on held-out autosomes')
    axis(d,'d','Two lower-frequency ALTs at three-ALT sites')
    for j,(tar,name,col) in enumerate(zip(COHORTS,NAMES,COLORS)):
        z=ranks[ranks.target==tar].set_index('scale').loc[['PHRED','SPLICE']]
        interval(d,100*z.estimate,np.arange(2)+(j-.5)*.20,100*z.ci_low,100*z.ci_high,col,['o','s'][j])
    d.axvline(0,color='.66',ls='--',lw=1);d.set_yticks([0,1],['AVI','Splicing']);d.set_ylim(1.55,-.55);d.set_xlabel('Pair-distance contrast (% of score range)')
    thresholds=read('T1_scan_counts').query("population=='ALL'").sort_values(['target','threshold'])
    thresholds['sites_in_interval']=thresholds.multi_alt_sites-thresholds.groupby('target').multi_alt_sites.shift(-1,fill_value=0)
    thresholds['next_threshold_exclusive']=thresholds.groupby('target').threshold.shift(-1)
    thresholds['percent_of_multi_ALT']=100*thresholds.sites_in_interval/thresholds.groupby('target').multi_alt_sites.transform('max')
    if (thresholds.sites_in_interval<0).any():raise ValueError('Nonmonotonic multi-ALT counts')
    save(fig,'Fig1',{'second_ALT_spectrum':thresholds,'a_occupancy':counts.reset_index(),'b_ERVs':shared,'c_ends':ends,'d_three_ALTs':ranks})

    pop=read('S14_population_patterns').copy()
    pop['pooling_pct']=100*pop.observed_between_population_only_sites/(pop.observed_between_population_only_sites+pop.observed_within_population_multi_ALT_sites)
    pop['reversal_pct']=100*pop.af_rank_reversal_sites/pop.af_rank_comparable_sites
    pts=read('S1_pca_points')
    m=read('S24_herv_time_models').query("family=='ERV1' and partition=='tail' and role=='secondary' and membership_scope=='nonoverlap_main' and status=='estimated'").set_index('region')
    if not m.index.is_unique or set(m.index)!=set(REGIONS+['all']) or m.loc[REGIONS].n.sum()!=m.loc['all','n'] or m.n_fixed_pairs.nunique()!=1:
        raise ValueError('Expected the same fixed panel in five disjoint regions and their union')
    regional=[]
    for omitted in ['none',*REGIONS]:
        z=m.loc[[r for r in REGIONS if r!=omitted]]
        est=z.estimate.mean()*100; se=np.sqrt(np.sum(z.se**2))*100/len(z)
        regional.append([omitted,len(z),int(z.n.sum()),est,se,est-norm.ppf(.975)*se,est+norm.ppf(.975)*se])
    equal=pd.DataFrame(regional,columns=['region_omitted','regions','people','pp_per_kyr','se','low','high'])
    equal.to_csv(out/'regional_time.tsv',sep='\t',index=False)
    fig=plt.figure(figsize=(8.3,6.45),layout='constrained');g=fig.add_gridspec(2,2)
    a=fig.add_subplot(g[0,0]);b=fig.add_subplot(g[0,1]);c=fig.add_subplot(g[1,0],projection='3d');d=fig.add_subplot(g[1,1])
    axis(a,'a','Multi-ALT status seen only after pooling');axis(b,'b','Frequency order switches between groups')
    sel=pop[pop.chrom.isin([f'chr{i}' for i in range(1,23)])].copy()
    for j,(tar,name,col) in enumerate(zip(COHORTS,NAMES,COLORS)):
        zz=sel[sel.target==tar]; x=zz.chrom.str[3:].astype(int)
        for ax,k in [(a,'pooling_pct'),(b,'reversal_pct')]:
            ax.scatter(x,zz[k],color=col,s=13,marker=['o','s'][j],label=name)
            ax.axhline(pop[(pop.target==tar)&(pop.chrom=='all_chromosomes')][k].item(),color=col,ls='--',lw=.9)
            ax.set_xticks([1,5,10,15,20,22]);ax.set_xlabel('Autosome')
    a.set_ylabel('Pooling-only / resolved sites (%)');b.set_ylabel('Rank reversal / comparable sites (%)');a.legend(frameon=False,fontsize=8,loc='center right')
    c.set_title('c   Genetic variation and sample age',loc='left',fontweight='bold',fontsize=10)
    for gr,col in [('ancient','#317e78'),('modern','#c06b36')]:
        v=pts[pts.cohort==gr]; c.scatter(v.pc1,v.pc2,v.age_bp/1000,c=col,s=2 if gr=='ancient' else 4,alpha=.45,linewidths=0,rasterized=True)
    c.set(xlabel='PC1',ylabel='PC2',zlabel='Age (kyr BP)');c.tick_params(labelsize=6,pad=0);c.view_init(21,-59);c.zaxis.labelpad=0
    axis(d,'d','Secondary ALT dosage at ERV1 tails')
    labels=['C','E','N','SE','SW','All people','Equal regions']
    for i,k in enumerate(REGIONS+['all']):
        r=m.loc[k];interval(d,[100*r.estimate],[i],np.array([100*r.ci_low]),np.array([100*r.ci_high]),'#245781' if k=='all' else '#59747a')
    r=equal.iloc[0];interval(d,[r.pp_per_kyr],[6],np.array([r.low]),np.array([r.high]),'#c06b36','s')
    d.set_yticks(range(7),labels);d.invert_yaxis();d.axvline(0,color='.66',ls='--',lw=1);d.set_xlabel('Case minus control (pp per millennium)')
    save(fig,'Fig2',{'a_b_groups':pop,'c_PC_age':pts,'d_regional_models':m.reset_index(),'d_equal_regions':equal})


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--paper-root',type=Path,required=True,help='paper/main with saved TSV tables')
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    import fcntl
    import os
    from tempfile import TemporaryDirectory
    a.out.mkdir(parents=True,exist_ok=True)
    with (a.out/'genome_history.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        with TemporaryDirectory(dir=a.out) as stage:
            temp=Path(stage)
            render(a.paper_root,temp)
            for f in sorted(temp.iterdir()):
                os.replace(f,a.out/f.name)
