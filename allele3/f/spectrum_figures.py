"""Figure data and publication graphics for the two-catalogue study."""
from spectrum_graphic import *
from scipy.stats import t as student
from matplotlib.ticker import PercentFormatter
coh=['gnomad','allofus'];lab=['gnomAD','All of Us']
C=[dark,pink];ranks=['R1','R2','R3']
def tables(d):
    a=counts(d['T1_scan_counts'])
    tab=a[['target','threshold_kind','threshold',*ranks,'alt_qualified_total']].copy()
    for k in ranks:tab[k+'_retention_pct']=100*tab[k]/tab.groupby('target')[k].transform('first')
    z=d['T1_scan_counts'].copy()
    z['R1']=z.sites_with_qualified_alt;z['R2']=z.multi_alt_sites;z['R3']=z.alt_qualified_total-z.R1-z.R2
    if not ((z.R1>=z.R2)&(z.R2>=z.R3)&(z.R3>=0)).all():raise ValueError('Bad site multiplicity')
    z['multi_pct']=100*z.R2/z.R1
    pop=d['S14_population_patterns'].copy()
    pop['classifiable']=pop.observed_within_population_multi_ALT_sites+pop.observed_between_population_only_sites
    pop['pool_only_pct']=100*pop.observed_between_population_only_sites/pop.classifiable
    pop['reversed_pct']=100*pop.af_rank_reversal_sites/pop.af_rank_comparable_sites
    h=pd.concat([d['threshold_'+p] for p in ('ALL','AFR')])
    f=pd.concat([d['functional_choice_'+p].assign(target=p) for p in coh])
    e=d['T8_matched_cohort_enrichment'].query("population=='ALL' and outcome=='multi_ALT'")
    arc=d['T2_region_enrichment'].query("population=='ALL' and reference=='archaic' and outcome=='multi_ALT'")
    ann=pd.concat([e.query("reference=='herv'"),arc])
    j=d['S13_joint_time']
    pivot=j[j.stage.isin(['catalog_ALT','mapped_GRCh37_ALT','exact_PVAR_REF_ALT','HQ_exact_ALT','fixed_epoch_callable_ALT']) & j.source.eq('herv_enrichment')].pivot(index=['family','partition','role'],columns='stage',values='n').reset_index()
    w=d['S8_allele_time'].query("family=='ERV1' and partition=='tail' and group=='case' and region=='all' and measurement_source=='all' and role in ['primary','secondary'] and source=='herv_enrichment'")
    q=d['S24_herv_time_models'].query("status=='estimated'").copy()
    for c in ['estimate','ci_low','ci_high']:q[c+'_pp']=q[c]*100
    ss=q.query("family=='ERV1' and partition=='tail' and membership_scope=='nonoverlap_main' and role=='secondary'")
    x=ss[ss.region!='all'];a=ss[ss.region=='all'].iloc[0]
    rows=[dict(analysis='pooled',estimate=a.estimate,ci_low=a.ci_low,ci_high=a.ci_high)]
    h0=student.ppf(.975,a.n_chromosome_sensitivity-1)*a.chromosome_jackknife_se
    rows.append(dict(analysis='chromosome deletion',estimate=a.estimate,ci_low=a.estimate-h0,ci_high=a.estimate+h0))
    for omit in ['none',*x.region]:
        y=x[x.region!=omit];s=y.estimate.mean();w0=1.959964*np.linalg.norm(y.se)/len(y)
        rows.append(dict(analysis='equal regions' if omit=='none' else 'omit '+omit,estimate=s,ci_low=s-w0,ci_high=s+w0))
    diag=pd.DataFrame(rows)
    if 'age_models' in d:diag=pd.concat([diag,d['age_models'].rename(columns={'contrast':'analysis'})],ignore_index=True)
    if 'erv1_arms' in d:diag=pd.concat([diag,d['erv1_arms'].rename(columns={'contrast':'analysis'})],ignore_index=True)
    return {'Table1':tab,'TableS1':z[['target','population','threshold_kind','threshold',*ranks,'multi_pct']],
            'TableS2':pop,'TableS3':h,'TableS4':f,'TableS5':e.query("reference=='alphagenome'"),
            'TableS6':w,'TableS7':ann,'TableS8':pivot,'TableS9':q,'TableS10':diag}
def grid(n=2,h=None):
    f,axs=plt.subplots(n//2,2,figsize=(8.5,h or (6.25 if n==4 else 3.95)),squeeze=False)
    f.subplots_adjust(left=.115,right=.976,bottom=.18 if n==2 else .12,top=.887 if n==2 else .929,wspace=.49,hspace=.57)
    return f,axs.ravel()
def title(a,s):
    a.set_title(s,loc='left',pad=10,fontsize=10.2,weight='bold')
    a.tick_params(labelsize=8.6,length=3,pad=3);a.set_axisbelow(True)
def legend(a,n=1):a.legend(frameon=False,fontsize=8.1,ncol=n,handlelength=1.5,columnspacing=.9,loc='best')
def pending(a,s):
    a.set(xticks=[],yticks=[]);a.spines[:].set_visible(False);a.set_facecolor('#F1F6F7')
    a.text(.5,.63,'PENDING',ha='center',va='center',color=gold,weight='bold',size=10,transform=a.transAxes)
    a.text(.5,.42,s,ha='center',va='center',size=9.2,linespacing=1.45,transform=a.transAxes)
def forest(a,labels,items,xname,ref=0,mult=1,cols=C):
    y=np.arange(len(labels))[::-1];a.axvline(ref,c='#8AA4B0',lw=1,ls='--')
    for i,(name,z) in enumerate(items):
        yy=y+(.11 if i==0 else -.11) if len(items)>1 else y
        z=np.asarray(z,float)*mult
        if not np.isfinite(z[:,0]).any():raise ValueError('No estimable rows for '+str(labels))
        a.errorbar(z[:,0],yy,xerr=np.abs(z[:,1:].T-z[:,0]),fmt=['o','s','D'][i],label=name,
                    ms=4.4,color=cols[i],capsize=2,lw=1.35)
    a.set_yticks(y,labels);a.set_ylim(-.62-(.78 if len(items)>1 else 0),len(y)-.40);a.set_xlabel(xname)
    if len(items)>1:a.legend(loc='lower center',ncol=2,frameon=False,fontsize=8,handlelength=1.3,borderpad=0)
    a.spines['left'].set_visible(False);a.tick_params(axis='y',length=0);a.grid(axis='x',color=light,lw=.45)
def stats(x,key,order,col='estimate'):return x.set_index(key).reindex(order)[[col,'ci_low','ci_high']].values
def both(x,key,order,col='estimate'):return [(b,stats(x[x.target==c],key,order,col)) for c,b in zip(coh,lab)]
def draw(t,d,out):
    plt.rcParams.update({'axes.labelsize':9,'font.size':9,'xtick.labelsize':8.5,'ytick.labelsize':8.5})
    def done(name):snapshot(f,out,'Fig'+str(name))
    a=t['Table1'];p=t['TableS2'];h=t['TableS3'];v=t['TableS4'];avi=t['TableS5'];epoch=t['TableS6'];ann=t['TableS7'];support=t['TableS8'];q=t['TableS9'];diag=t['TableS10']
    pan=d['S1_pca_points'];pop=p[p.chrom=='all_chromosomes'].set_index('target').loc[coh]
    f,ax=grid(4)
    for i,c in enumerate(coh):
        z=a[a.target==c].sort_values('threshold')
        title(ax[i],['a   gnomAD by allele count','b   All of Us by allele frequency'][i])
        for j,r in enumerate(ranks):
            ax[i].plot(range(4),z[r],marker=['o','s','D'][j],label='ALT'+str(j+1),color=colors[j],lw=1.8,ms=4.5)
        ax[i].set(yscale='log',ylim=(4e3,2e9),xticks=range(4),xticklabels=[['≥1','≥2','≥5','≥10'],['>0','≥10⁻⁵','≥10⁻⁴','≥10⁻³']][i],ylabel='Positions supporting rank',xlabel=['Minimum AC','Minimum AF'][i]);ax[i].grid(axis='y',color=light,lw=.5)
        ax[i].legend(loc='lower left',frameon=False,ncol=3,fontsize=7.6,columnspacing=.9,handlelength=1)
    title(ax[2],'c   One copy in gnomAD')
    single=100-a[a.target=='gnomad'].sort_values('threshold').iloc[1][[r+'_retention_pct' for r in ranks]].to_numpy(float)
    ax[2].bar(['ALT1','ALT2','ALT3'],single,color=colors,width=.64);ax[2].set(ylim=(0,101),ylabel='Singleton share (%)')
    for j,r in enumerate(single):ax[2].text(j,r+3,f'{r:.2f}%',ha='center',size=9)
    title(ax[3],'d   Population dependence')
    for i,col in enumerate(['pool_only_pct','reversed_pct']):
        ax[3].bar(np.arange(2)+(i-.5)*.37,pop[col],width=.35,label=['Pooling only','Rank reversal'][i],color=[teal,pink][i])
    ax[3].set(xticks=range(2),xticklabels=lab,ylabel='Eligible sites (%)',ylim=(0,71));legend(ax[3],2);done(1)
    f,ax=grid(4)
    for i,c in enumerate(coh):
        title(ax[i],'ab'[i]+'   '+lab[i]+' frequency and impact')
        if 'af_avi' not in d or d['af_avi'].query("scope=='autosomes' and cohort==@c and scored>=20").empty:pending(ax[i],'Mean AVI PHRED by log AF\nfor ALT1, ALT2 and ALT3');continue
        for r in range(1,4):
            z=d['af_avi'];z=z[(z.cohort==c)&(z.scope=='autosomes')&(z['rank']==r)&(z.scored>=20)].sort_values('geo_af')
            if z.empty:continue
            ax[i].plot(z.geo_af,z.mean_PHRED,marker='o',ms=3,lw=1.3,label='ALT'+str(r),c=colors[r-1])
            ax[i].fill_between(z.geo_af.to_numpy(float),z.ci_low.to_numpy(float),z.ci_high.to_numpy(float),color=colors[r-1],alpha=.14)
        ax[i].set(xscale='log',xlabel='Allele frequency',ylabel='Mean AVI PHRED');legend(ax[i],3)
    title(ax[2],'c   Mean AVI in genomic windows')
    forest(ax[2],['Low','High'],both(avi.query("sensitivity=='exclude_mask'"),'region',['AVI_mean_avi_low','AVI_mean_avi_high'],'oe'),'Multi-ALT observed / expected',1)
    title(ax[3],'d   Similarity to ALT1')
    z=v.query("design=='two_observed_ALT' and readout=='PHRED'")
    forest(ax[3],['Direct','Calibrated'],both(z,'metric',['selected_minus_alternative','excess_selected_score_over_context_null']),'Difference in similarity × 1,000',mult=1000);done(2)
    f,ax=grid(4);title(ax[0],'a   Genetic coordinates and age');cloud(ax[0],pan,False)
    title(ax[1],'b   Ancient sampling through time')
    pc=d['S1_pca_counts'];pc=pc[(pc.cohort=='ancient')&(pc.age_from_bp<10000)]
    ax[1].bar(pc.age_from_bp/1000+.5,pc.n_plotted,width=.86,color=teal);ax[1].set(xlim=(10,0),xlabel='Millennia before present',ylabel='Genomes')
    title(ax[2],'c   ERV1 tail nucleotides')
    z=support.query("family=='ERV1' and partition=='tail'").set_index('role').loc[['primary','secondary','additional']]
    for j,r in enumerate(z.itertuples()):
        pct=r.HQ_exact_ALT/r.catalog_ALT*100
        ax[2].bar(j,pct,width=.63,color=colors[j]);ax[2].text(j,pct+.6,f'{int(r.HQ_exact_ALT):,}',ha='center',fontsize=9)
    ax[2].set(xticks=range(3),xticklabels=['ALT1','ALT2','ALT3'],ylim=(0,19),ylabel='High-quality match (%)')
    title(ax[3],'d   Autosomal temporal panel')
    if 'epoch_rank' not in d:pending(ax[3],'Fixed-panel frequency change\nby modern AF rank')
    else:
        u=d['epoch_rank'].copy();u['tot']=u.af*u.loci
        for rank,z in u.groupby('rank'):
            s=z.groupby('epoch').sum(numeric_only=True);v0=100*s.tot/s.loci
            ax[3].plot(9.5-np.arange(10),(v0-v0.loc[9]).values[::-1],marker='o',ms=3,label=f'ALT{rank}',color=colors[int(rank)-1])
        ax[3].set(xlim=(10,0),xlabel='Millennia before present',ylabel='Change since oldest bin (pp)');legend(ax[3])
    done(3)
    f,ax=grid()
    title(ax[0],'a   Endogenous retroviral repeats')
    families=['ERV1','ERVK','ERVL','ERVL-MaLR'];mz=ann.query("sensitivity=='exclude_mask'")
    forest(ax[0],families,both(mz,'region',families,'oe'),'Observed / expected',1)
    title(ax[1],'b   Archaic ancestry maps')
    maps=['Altai.2013','Denisova.2013','Altai','Chagyr','Denisova25','Denisova3','Vindija']
    forest(ax[1],['1KG Altai','1KG Denisova','UKB Altai','UKB Chagyr','UKB Den. 25','UKB Den. 3','UKB Vindija'],both(mz,'region',['archaic:'+k for k in maps],'oe'),'Observed / expected',1);done(4)
    q0=q.query("membership_scope=='nonoverlap_main'");e1=q0[q0.family=='ERV1'];u=e1.query("partition=='tail' and role=='secondary'")
    parts=['head','body','tail','short_element'];partlab=['Head','Body','Tail','Short']
    regions=['all','C','E','N','SE','SW'];score='Difference in slope (pp per 1,000 yr)'
    f,ax=grid(4);title(ax[0],'a   Matched ERV1 panels')
    forest(ax[0],partlab,[(label,stats(e1[(e1.region=='all')&(e1.role==k)],'partition',parts)) for label,k in [('ALT1','primary'),('ALT2','secondary')]],score,mult=100)
    title(ax[1],'b   ERV1 tail ALT2 by region')
    forest(ax[1],['Pooled',*regions[1:]],[('',stats(u,'region',regions))],score,mult=100,cols=[pink])
    title(ax[2],'c   Sources of uncertainty')
    forest(ax[2],['People','Chr. deletion','Equal regions'],[('',diag.iloc[:3][['estimate','ci_low','ci_high']].values)],score,mult=100)
    title(ax[3],'d   ERV1 and control slopes')
    if 'erv1_arms' not in d or not d['erv1_arms'].query('max_age==10000').status.eq('estimated').all():pending(ax[3],'Separate slopes in the same people\nat the same matched loci')
    else:
        z=d['erv1_arms'];forest(ax[3],['ERV1','Control','Difference'],[('',stats(z[z.max_age==10000],'contrast',['case_mean','control_mean','paired_difference']))],'Slope (pp per 1,000 yr)',mult=100)
    done(5)
    f,ax=grid()
    for i,c in enumerate(coh):
        title(ax[i],'ab'[i]+'   '+lab[i])
        z=t['TableS1'];z=z[(z.target==c)&(z.threshold==[1,0][i])].sort_values('multi_pct')
        ax[i].barh(z.population,z.multi_pct,color=[pink if k=='ALL' else teal for k in z.population]);ax[i].set_xlabel('Positions with ≥2 ALT alleles (%)')
    done('S1')
    f,ax=grid()
    for i,k in enumerate(['pool_only_pct','reversed_pct']):
        title(ax[i],['a   Pooling only','b   AF rank reversal'][i])
        for j,c in enumerate(coh):
            z=p[(p.target==c)&(p.chrom!='all_chromosomes')]
            ax[i].scatter(np.arange(len(z)),z[k],s=17,color=C[j],label=lab[j],marker=['o','s'][j])
        ix=[0,4,9,14,19,22,23];ax[i].set(xticks=ix,xticklabels=['1','5','10','15','20','X','Y'],xlabel='Chromosome',ylabel='Eligible positions (%)');ax[i].legend(loc='lower left',frameon=False)
    done('S2')
    f,ax=grid()
    for i,b in enumerate(['2-5','21+']):
        title(ax[i],['a   Partner AC of 2–5','b   Partner AC of 21 or more'][i])
        z=d['sampling'];z=z[(z.partner_AC_band==b)&(z.rarer_AC<=5)].sort_values('rarer_AC')
        for j,k in enumerate(['observed_fraction','expected_high']):
            ax[i].plot(z.rarer_AC,100*z[k],marker='o',color=[pink,teal][j],label=['Observed','Null upper bound'][j])
        ax[i].set(xlabel='Rarer allele count',xticks=range(1,6),ylabel='Pooling only (%)',ylim=(0,79));legend(ax[i])
    done('S3')
    f,ax=grid()
    for i,pp in enumerate(['ALL','AFR']):
        title(ax[i],'ab'[i]+'   '+pp+' anchors')
        z=h.query("design=='extremes' and measure=='RD_vs_first' and population==@pp")
        forest(ax[i],['0.01%','0.03%','0.1%'],[(l,stats(z[z.endpoint==k],'extra_AF_cutoff',[.0001,.0003,.001])) for l,k in [('One extra','exactly_one'),('Both extra','both')]],'Difference per 100,000 anchors')
    done('S4')
    f,ax=grid()
    for i,name in enumerate(['two_observed_ALT','three_observed_ALT']):
        title(ax[i],['a   ALT2 at two-ALT sites','b   ALT3 at three-ALT sites'][i])
        z=v[(v.design==name)&(v.metric=='excess_selected_score_over_context_null')]
        forest(ax[i],['PHRED','Raw AVI','Splicing'],both(z,'readout',['PHRED','RAW','SPLICE']),'Calibrated excess × 1,000',mult=1000)
    done('S5')
    f,ax=grid()
    for i,k in enumerate(['low','high']):
        title(ax[i],['a   Low windows','b   High windows'][i])
        keys=['mean_avi','sd_site_mean','mean_alt_range','mean_abs_gradient','high_fraction','low_fraction']
        forest(ax[i],['Mean','Site s.d.','ALT range','Gradient','High fraction','Low fraction'],both(avi.query("sensitivity=='exclude_mask'"),'region',['AVI_'+x+'_'+k for x in keys],'oe'),'Observed / expected',1)
    done('S6')
    f,ax=grid()
    for i,k in enumerate(['pc1','pc2']):
        title(ax[i],'ab'[i]+'   '+k.upper()+' by date')
        z=pan[(pan.cohort=='ancient')&(pan.age_bp<10000)]
        g=z.groupby(z.age_bp//1000)[k];x=np.arange(10)+.5
        ax[i].fill_between(x,g.quantile(.05).values,g.quantile(.95).values,alpha=.18,color=teal,label='5th–95th percentile')
        ax[i].plot(x,g.median().values,color=teal,marker='o',ms=4,label='Median')
        ax[i].set(xlim=(10,0),xlabel='Millennia before present',ylabel=k.upper());legend(ax[i])
    done('S7')
    f,ax=grid()
    for i,role in enumerate(['primary','secondary']):
        z=epoch[epoch.role==role];u=z[z.cohort=='ancient'].sort_values('start_bp');m=z[z.cohort=='modern'].iloc[0]
        title(ax[i],'ab'[i]+'   ERV1 tail ALT'+str(i+1)+f'  ·  {int(m.n_fixed_contrasts):,} nucleotides')
        x=u.start_bp/1000+.5
        ax[i].fill_between(x.values,100*u.ci_low.values,100*u.ci_high.values,color=C[i],alpha=.15)
        ax[i].plot(x,100*u.mean_AF,marker='o',ms=4,color=C[i])
        ax[i].scatter(-.65,100*m.mean_AF,c=gold,marker='D',s=24);ax[i].axvline(0,color=light)
        ax[i].set(xlim=(10,-1.25),xticks=[10,8,6,4,2,-.65],xticklabels=['10','8','6','4','2','Modern'],xlabel='Millennia before present',ylabel='Mean AF (%)')
    done('S8')
    f,ax=grid()
    for i,k in enumerate(['ERV1','ERVK']):
        title(ax[i],'ab'[i]+'   '+k+' second ALT')
        z=q0.query("region=='all' and family==@k and role=='secondary'")
        order=[s for s in parts if s in set(z.partition)]
        forest(ax[i],[s.title().split('_')[0]+' ('+str(int(z[z.partition==s].n_fixed_pairs.iloc[0]))+')' for s in order],[('',stats(z,'partition',order))],score,mult=100,cols=[C[i]])
    done('S9')
    f,ax=grid();title(ax[0],'a   Equal weight across regions')
    forest(ax[0],['All five','Omit C','Omit E','Omit N','Omit SE','Omit SW'],[('',diag.iloc[2:8][['estimate','ci_low','ci_high']].values)],score,mult=100,cols=[pink])
    title(ax[1],'b   Regional sample sizes')
    z=e1.query("partition=='tail' and role=='secondary' and region!='all'").set_index('region').loc[regions[1:]]
    ax[1].bar(z.index,z.n,color=teal);ax[1].set_ylabel('Complete cases');ax[1].set_xlabel('Region');done('S10')
