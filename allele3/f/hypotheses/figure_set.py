"""Figure set"""

# Append locally measured results to the publication products.
from pathlib import Path
import numpy as np
import pandas as pd

from shared import BANDS, POPS, targets


def collect(args, root):
    extra={}
    paths=[]
    if args.dose_results:
        d=args.dose_results
        paths.extend([d/'effects.tsv',d/'common_support.tsv',d/'step5_settings.json'])
        e=pd.read_table(paths[-3])
        for pop in POPS:
            estimate=e.query("population==@pop and endpoint=='any' and impact=='all' and design=='extremes' and measure=='RR_vs_first'").estimate.item()
            old=pd.read_table(root/'cross_cohort'/pop/'estimates.tsv')
            target=old.query("endpoint=='any_additional' and contrast=='balanced_vs_low_MAF_all'").estimate.item()
            if not np.isclose(estimate,target,equal_nan=True):
                raise ValueError(f'Dose input does not reproduce the archived primary RR for {pop}')
        extra['dose']=e
        extra['support']=pd.read_table(d/'common_support.tsv')
    if args.signed_results:
        d=args.signed_results
        paths.extend([d/'signed_sites.tsv',d/'signed_estimates.tsv',d/'closer_fraction_missingness_bounds.tsv'])
        sites=pd.read_table(d/'signed_sites.tsv')
        keys=['population','chrom','pos','ref','anchor','extra','rival','eligible_on_chrom','sampled_on_chrom']
        expected=pd.concat([targets(root/'cross_cohort',p) for p in POPS])
        pd.testing.assert_frame_equal(sites[keys].sort_values(keys).reset_index(drop=True),
                                      expected[keys].sort_values(keys).reset_index(drop=True),check_dtype=False)
        e=pd.read_table(d/'signed_estimates.tsv')
        if not e.complete.gt(0).any():
            raise ValueError('No measured signed profiles to add to the manuscript')
        extra['signed']=e
        extra['bounds']=pd.read_table(d/'closer_fraction_missingness_bounds.tsv')
        extra['signed_models']=sites.loc[sites.status.eq('complete'),['model','semantics','features']].drop_duplicates()
    if args.matched_results:
        odds=[]; both=[]; orientation=[]
        for d in args.matched_results:
            paths.extend([d/'site_audit.tsv',d/'conditional_OR.tsv',d/'both_extra.tsv',d/'orientation.tsv'])
            audit=pd.read_table(d/'site_audit.tsv')
            pops=audit.population.unique()
            if len(pops)!=1 or pops[0] not in POPS:
                raise ValueError('Expected one matched population')
            pop=pops[0]
            rates=pd.read_table(root/'cross_cohort'/pop/'rates.tsv').groupby('MAF_bin')[['extra_one','extra_two']].sum()
            for k,col in [(1,'extra_one'),(2,'extra_two')]:
                actual=audit[audit.extra_count.eq(k)].groupby('band').size().reindex(rates.index,fill_value=0)
                if not np.array_equal(actual.to_numpy(),rates[col].to_numpy()):
                    raise ValueError('Matched panel event counts differ from archive')
            odds.append(pd.read_table(d/'conditional_OR.tsv').assign(population=pop))
            both.append(pd.read_table(d/'both_extra.tsv').assign(population=pop))
            orientation.append(pd.read_table(d/'orientation.tsv').assign(population=pop))
        extra['matched']=pd.concat(odds)
        extra['both_profiles']=pd.concat(both)
        extra['orientation']=pd.concat(orientation)
        if extra['matched'].duplicated(['population','contrast']).any():
            raise ValueError('Duplicate population in matched inputs')
    return extra,paths


# Figure set
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

COLORS=['#126878','#b95730']
LABELS=['1–5','5–10','10–20','20–30','30–40','40–50']
EXT=[BANDS[0],BANDS[-1]]
RC={'font.family':'DejaVu Sans','font.size':8.5,'axes.spines.top':False,'axes.spines.right':False,
    'axes.titlesize':9.5,'axes.labelsize':8.5,'legend.frameon':False,'pdf.fonttype':42}
POP_LABEL={'ALL':'Pooled','AFR':'AFR'}


def archive(root):
    src=root/'submission'/'source_data'
    std=pd.read_table(src/'standardized_rates.tsv').query("impact=='all'").copy()
    std['one_per_100k']=std.any_per_100k-std.both_per_100k
    effects=[]
    for p in POPS:
        g=std[std.population==p].set_index('band').loc[EXT]
        if len(g)!=2 or g.weight.nunique()!=1 or min(g.weight)<=0:
            raise ValueError('Mismatched standardization denominators')
        for k in ['one','both','any']:
            level=g[k+'_per_100k']
            effects.append([p,k,*level.tolist(),level.iloc[1]-level.iloc[0]])
    rd=pd.DataFrame(effects,columns=['population','outcome','low','balanced','difference'])
    x=pd.read_excel(root/'submission/Fig3.out.xlsx',sheet_name='a_b_crude_rates')
    raw=pd.read_table(src/'raw_rates.tsv')
    cols=['tested','extra_one','extra_two']
    if x.duplicated(['population','change','MAF_bin']).any() or len(x)!=72:
        raise ValueError('Expected six oriented substitutions and six bands for each population')
    check=x.groupby(['population','MAF_bin'])[cols].sum().sort_index()
    pd.testing.assert_frame_equal(check,raw.rename(columns={'band':'MAF_bin'}).set_index(['population','MAF_bin'])[cols].sort_index(),check_dtype=False)
    changes=sorted(x.change.unique())
    leverage=[]
    for pop in POPS:
        g=x[x.population==pop].pivot(index='change',columns='MAF_bin',values=cols)
        for omit in ['none',*changes]:
            z=g if omit=='none' else g.drop(omit)
            # A second, deliberately coarser, standardization uses just six changes.
            w=z['tested'][EXT].min(axis=1)
            rates=(z['extra_two'][EXT]/z['tested'][EXT]).mul(w,axis=0).sum()/w.sum()*1e5
            leverage.append([pop,omit,w.sum(),*z['extra_two'][EXT].sum().tolist(),*rates.tolist(),
                             rates.iloc[1]-rates.iloc[0],rates.iloc[1]/rates.iloc[0] if rates.iloc[0] else np.nan])
    lev=pd.DataFrame(leverage,columns=['population','omitted','weight','events_low','events_balanced',
                              'low_per_100k','balanced_per_100k','RD','RR'])
    cf=pd.read_table(src/'cross_fitted_choice.tsv')
    cf['retained_pct']=100*cf.supported/cf.total
    cf['half_width_pp']=50*(cf.ci_high-cf.ci_low)
    panels=[targets(root/'cross_cohort',p) for p in POPS]
    z=panels[0].merge(panels[1],on=['chrom','pos'],suffixes=('_all','_afr'))
    equal=np.logical_and.reduce([z[a+'_all']==z[a+'_afr'] for a in ['ref','anchor','extra','rival']])
    overlap=pd.DataFrame([dict(pooled=len(panels[0]),AFR=len(panels[1]),shared=len(z),same_roles=int(equal.sum()),
                               unique=len(panels[0])+len(panels[1])-len(z))])
    weak=pd.read_table(root/'T8b_matched_alt_similarity.tsv').query("metric=='normalized_weak_pair_distance_minus_other_pairs' and sensitivity=='exclude_mask' and scale in ['PHRED','SPLICE']").copy()
    families=['ERV1','ERVK','ERVL','ERVL-MaLR']
    erv=pd.concat([pd.read_table(root/file).query("outcome=='multi_ALT' and sensitivity=='exclude_mask' and population=='ALL' and region in @families").assign(universe=label)
                   for file,label in [('T2_region_enrichment.tsv','Native'),('T8_matched_cohort_enrichment.tsv','Shared')]])
    if weak.duplicated(['population','scale','target']).any() or len(weak)!=8 or len(erv)!=16 or erv.duplicated(['target','region','universe']).any():
        raise ValueError('Incomplete or duplicated weak-ALT or ERV estimates')
    return dict(standardized=std,components=rd,changes=x,omissions=lev,raw=raw,calibration=cf,overlap=overlap,weak_pairs=weak,erv_support=erv)


def save(fig,out,name,sheets):
    fig.savefig(out/(name+'.png'),dpi=270,bbox_inches='tight')
    fig.savefig(out/(name+'.pdf'),bbox_inches='tight')
    plt.close(fig)
    with pd.ExcelWriter(out/(name+'.out.xlsx'),engine='openpyxl') as w:
        for k,v in sheets.items():
            v.to_excel(w,sheet_name=k,index=False)
            w.sheets[k].freeze_panes='A2'


def figures(data,out,extra):
    plt.rcParams.update(RC)
    rd,lev,raw,cf=(data[k] for k in ('components','omissions','raw','calibration'))
    has_signed='signed' in extra
    fig,axs=plt.subplots(2 if has_signed else 1,2,figsize=(7.1,5.5 if has_signed else 3.05),layout='constrained')
    ax,b=axs.ravel()[:2]
    for j,p in enumerate(POPS):
        g=rd[rd.population==p].set_index('outcome')
        for i,(k,col,lab) in enumerate(zip(['one','both'],COLORS,['Exactly one','Both'])):
            ax.bar(j+(i-.5)*.32,g.loc[k,'difference'],.30,color=col,label=lab if j==0 else None)
            ax.text(j+(i-.5)*.32,g.loc[k,'difference']+.025,f"{g.loc[k,'difference']:.2f}",ha='center',fontsize=8)
    ax.set_title('a   Components of the absolute difference',loc='left',weight='bold')
    ax.set(ylabel='Balanced minus low MAF\n(reports per 100,000 anchors)',xticks=[0,1],xticklabels=['Pooled','AFR'])
    ax.axhline(0,lw=.6,c='gray'); ax.margins(y=.16); ax.legend(loc='upper right',fontsize=7)
    omit=lev[lev.population=='ALL'].omitted.tolist()
    for j,p in enumerate(POPS):
        g=lev[lev.population==p].set_index('omitted').loc[omit]
        b.scatter(g.RD,np.arange(len(g))+(j-.5)*.25,s=21,marker=['o','s'][j],color=COLORS[j],label=POP_LABEL[p])
    b.set_title('b   Sensitivity to the anchor substitution',loc='left',weight='bold')
    b.axvline(0,color='.65',lw=.8); b.set_yticks(range(len(omit)),['All six']+['Omit '+s for s in omit[1:]])
    b.invert_yaxis();b.set_xlabel('Both-extra rate difference per 100,000\n(standardized by substitution)');b.legend(fontsize=7)
    sheets={k:data[k] for k in ('standardized','components','changes','omissions')}
    if has_signed:
        g=extra['signed']
        sheets['signed_distances']=g
        sheets['missingness']=extra['bounds']
        for axis,k,title in zip(axs[1],['extra_anchor_advantage','excess_advantage_over_context_null'],
                                ['c   Extra-to-REF minus extra-to-anchor','d   Excess over nucleotide-identity null']):
            axis.axvline(0,lw=.8,color='.65')
            for j,p in enumerate(POPS):
                r=g[(g.population==p)&(g.metric==k)].iloc[0]
                if np.isfinite(r.estimate):
                    axis.scatter(r.estimate,j,color=COLORS[j])
                    if np.isfinite([r.ci_low,r.ci_high]).all():
                        axis.hlines(j,r.ci_low,r.ci_high,color=COLORS[j])
                else:
                    axis.text(.02,j,'Not estimable',transform=axis.get_yaxis_transform())
            axis.set_title(title,weight='bold',loc='left',fontsize=8.5)
            axis.set_yticks([0,1],['Pooled','AFR']);axis.set_ylim(1.5,-.5)
            axis.set_xlabel('Signed-track distance advantage')
    save(fig,out,'Fig5',sheets)
    fig,axs=plt.subplots(1,2,figsize=(7.1,2.85),layout='constrained')
    for ax,k,lab in zip(axs,['extra_one','extra_two'],['a   Exactly one extra ALT','b   Both extra ALTs']):
        for j,p in enumerate(POPS):
            z=raw[raw.population==p].set_index('band').loc[list(BANDS)]
            ax.plot(range(6),1e5*z[k]/z.tested,'o-',ms=3.5,color=COLORS[j],label=POP_LABEL[p])
        ax.set_title(lab,loc='left',weight='bold');ax.set_xticks(range(6),LABELS,rotation=25)
        ax.set(xlabel='Anchor MAF (%)',ylabel='Crude reports per 100,000',ylim=(0,None));ax.legend(fontsize=7)
    save(fig,out,'FigS3',{'raw_rates':raw})
    fig,axs=plt.subplots(1,2,figsize=(7.1,2.7),layout='constrained',sharey=True)
    changes=sorted(data['changes'].change.unique())
    for ax,p in zip(axs,POPS):
        z=data['changes'].query('population==@p').pivot(index='change',columns='MAF_bin',values='extra_two').loc[changes,EXT]
        for j,b in enumerate(EXT):
            ax.bar(np.arange(6)+(j-.5)*.34,z[b],.32,label=['Low MAF','Balanced'][j],color=COLORS[j])
        ax.set_title(POP_LABEL[p],loc='left',weight='bold');ax.set_xticks(range(6),changes,rotation=25)
        ax.set_xlabel('Oriented anchor substitution');ax.yaxis.set_major_locator(MaxNLocator(integer=True))
    axs[0].set_ylabel('Both-extra events (raw count)');axs[-1].legend(fontsize=7)
    save(fig,out,'FigS4',{'change_counts':data['changes']})
    fig,axs=plt.subplots(1,2,figsize=(7.1,3),layout='constrained')
    models=['context_change','context_change_MAF','context_change_MAF_AN']
    for i,(p,score) in enumerate((p,s) for p in POPS for s in ('PHRED','SPLICE')):
        z=cf[(cf.population==p)&(cf.score==score)].set_index('strata').loc[models]
        for ax,field in zip(axs,['retained_pct','half_width_pp']):
            ax.plot(range(3),z[field],marker=['o','s'][i%2],ls=['-','--'][i%2],ms=4,color=COLORS[i//2],label=POP_LABEL[p]+' '+('AVI' if score=='PHRED' else 'splice'))
    for ax,title,y in zip(axs,['a   Eligible sites retained','b   Precision of the calibrated excess'],['Supported sites (%)','95% CI half-width (pp)']):
        ax.set_title(title,weight='bold',loc='left');ax.set_xticks(range(3),['Context','+ MAF','+ AN']);ax.set_ylabel(y);ax.set_xlabel('External calibration strata')
    axs[1].legend(fontsize=6.7)
    save(fig,out,'FigS5',{'external_calibration':cf})

    labels={'gnomad':'gnomAD','allofus':'All of Us'}
    for name,k,groups,lines,axis_labels,baseline,title,xlab in [
        ('FigS6','weak_pairs',POPS,['PHRED','SPLICE'],['AVI','Splicing'],0,'Three reported ALTs','Pair-distance difference (% of score range)'),
        ('FigS7','erv_support',('gnomad','allofus'),['ERV1','ERVK','ERVL','ERVL-MaLR'],['ERV1','ERVK','ERVL','ERVL-MaLR'],1,'Masked site universes','Observed / expected multi-ALT sites')]:
        fig,axs=plt.subplots(1,2,figsize=(7.1,2.75),layout='constrained',sharex=True,sharey=True)
        for ax,key in zip(axs,groups):
            weak=k=='weak_pairs'
            values=data[k]
            sel=values[values.population.eq(key) if weak else values.target.eq(key)]
            designs=['gnomad','allofus'] if weak else ['Native','Shared']
            for j,design in enumerate(designs):
                z=sel[sel.target.eq(design) if weak else sel.universe.eq(design)].set_index('scale' if weak else 'region').loc[lines]
                val=z['estimate' if weak else 'oe']; scale=100 if weak else 1
                ax.errorbar(val*scale,np.arange(len(z))+(j-.5)*.22,xerr=np.array([val-z.ci_low,z.ci_high-val])*scale,
                        fmt=['o','s'][j],ms=4,lw=1.2,capsize=2,color=COLORS[j],label=labels.get(design,design))
            ax.axvline(baseline,lw=.8,color='.65')
            ax.set_title(title+' · '+labels.get(key,POP_LABEL.get(key,key)),loc='left',weight='bold')
            ax.set_yticks(range(len(lines)),axis_labels);ax.set_xlabel(xlab);ax.margins(y=.35)
        axs[0].invert_yaxis();axs[-1].legend(fontsize=7)
        save(fig,out,name,{k:data[k]})




def supplemental(out, extra, sampling, existing=7):
    """Only number panels supported by finite estimates, keeping a continuous sequence."""
    added={}
    if 'dose' in extra:
        data=extra['dose']
        risk=data.query("design=='dose' and endpoint=='any' and measure=='risk'")
        if np.isfinite(risk.estimate).any():
            fig,axes=plt.subplots(1,2,figsize=(7.1,3.0),layout='constrained')
            for axis,pop in zip(axes,POPS):
                for field,label,col in [('all','All anchors','#404040'),('lower','Lower AVI',COLORS[0]),('high','High AVI',COLORS[1])]:
                    g=risk.query('population==@pop and impact==@field').set_index('band').reindex(BANDS)
                    if not np.isfinite(g.estimate).any(): continue
                    axis.plot(range(6),g.estimate,'o-',ms=3,c=col,label=label)
                    axis.vlines(range(6),g.ci_low,g.ci_high,color=col,lw=.8)
                axis.set(title=POP_LABEL[pop],xticks=range(6),xticklabels=LABELS,
                         xlabel='Anchor MAF (%)',ylabel='Standardized reports per 100,000')
                axis.tick_params(axis='x',rotation=25)
                axis.legend(fontsize=7)
            name=f'FigS{existing+len(added)+1}'
            save(fig,out,name,{'standardized_rates':risk,'common_support':extra['support']})
            added[name]='Dose response across six MAF bands with common support and chromosome intervals'
    if sampling is not None and not sampling.empty:
        fig,axes=plt.subplots(1,2,figsize=(7.4,3.1),layout='constrained')
        for band,g in sampling.groupby('partner_AC_band',sort=False):
            g=g.sort_values('rarer_AC')
            x=g.rarer_AC.to_numpy()
            line,=axes[0].plot(x,100*g.observed_fraction,'o-',ms=3,label=str(band))
            color=line.get_color()
            axes[0].vlines(x,100*g.expected_low,100*g.expected_high,color=color,alpha=.6)
            axes[0].scatter(x,100*g.expected_high,marker='_',color=color)
            axes[1].plot(x,100*g.excess_over_upper,'o-',ms=3,color=color)
            axes[1].vlines(x,100*g.ci_low,100*g.ci_high,color=color,lw=.9)
        for ax in axes: ax.set_xlabel('Rarer ALT allele count')
        axes[0].set_ylabel('Pooling-only sites (%)')
        axes[0].set_title('Observed frequency and sampling envelope')
        axes[0].legend(title='Partner AC',fontsize=6,title_fontsize=7)
        axes[1].axhline(0,color='.65',lw=.7)
        axes[1].set_title('Excess over the upper sampling estimate')
        axes[1].set_ylabel('Difference (percentage points)')
        name=f'FigS{existing+len(added)+1}'
        save(fig,out,name,{'sampling_calibration':sampling})
        added[name]='Population pooling and its sampling envelope by allele count'
    return added
