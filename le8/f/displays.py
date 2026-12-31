"""Figures use aggregate data only. All estimated models remain visible."""
import numpy as np
import pandas as pd
from pqtl_report import plt,deep,blue,muted,orange,teal,workbook
from matplotlib.colors import LinearSegmentedColormap
from textwrap import shorten
CV=['cvd_cad','cvd_afib','stroke_i']
COLORS=['#9299a7','#c38a4d',blue,'#83578e','#009e92',deep]
from six import LABELS as LAB
CODES=['M'+str(i+1) for i in range(6)]

def heat(ax,m,names=None):
    values=m.to_numpy(float)
    cm=LinearSegmentedColormap.from_list('AUC',['#edf3f6','#b0ddda','#209889','#124054'])
    ax.imshow(np.ma.masked_invalid(values),cmap=cm,aspect='auto',vmin=.5,vmax=.9)
    ax.set_xticks(range(len(m.columns)),m.columns)
    ax.set_yticks(range(len(m)),names if names is not None else m.index)
    for i,row in enumerate(values):
        for j,v in enumerate(row):
            ax.text(j,i,f'{v:.3f}' if np.isfinite(v) else '—',ha='center',va='center',
                    color='white' if v>.745 else deep,fontsize=8.5,weight='bold' if v>.8 else 'normal')

def comparison(six,contrasts,order,names,legacy=False):
    v=six.pivot(index='Y',columns='id',values='AUC').reindex(index=order,columns=[k for k in CODES if k in set(six.id)])
    fig,(a,b)=plt.subplots(1,2,figsize=(11,max(4.1,.32*len(v)+2.2)),gridspec_kw={'width_ratios':[1.6,1]})
    fig.subplots_adjust(left=.20,right=.964,top=.83,bottom=.19,wspace=.12)
    heat(a,v,names)
    z=contrasts[(contrasts.id=='M6')&(contrasts.versus=='M3')].set_index('Y').reindex(order)
    y=np.arange(len(v))
    b.axvline(0,color=muted,lw=.9,ls='--')
    for i,r in enumerate(z.itertuples()):
        color=teal if r.lower>0 else blue
        b.hlines(i,r.lower,r.upper,color=color,lw=1.5)
        b.scatter(r.delta_AUC,i,c=color,s=24)
    b.set(yticks=[],ylim=(len(v)-.5,-.5),xlabel='Paired ΔAUC and 95% CI')
    a.set_title('a    Held-out AUC',loc='left',weight='bold',pad=10)
    b.set_title('b    M6 versus M3',loc='left',weight='bold',pad=10)
    fig.text(.03,.947,'How much discrimination comes from the components?',fontsize=15,weight='bold',color=deep)
    fig.text(.03,.090,'      '.join(k+'   '+l for k,l in zip(CODES,LAB) if k in v.columns),fontsize=8.7,color=deep,weight='bold')
    text='C = covariates. G = disease PGS. Exploratory M4 adjusts each component for its own PGS before averaging. A dash indicates unavailable data.'
    if 'M4' not in v.columns:text='C = covariates. G = disease-specific PGS.'
    if legacy:text='Archived runs. M4 needs refitting on individual data. C = covariates. G = disease PGS. New models are selected separately.'
    fig.text(.03,.039,text,fontsize=8.7,color=deep)
    return fig

def focus(v):
    c=v.copy()
    c['term_label']=c.Y+'   '+c.term
    fig,axs=plt.subplots(1,2,figsize=(12,5.4))
    fig.subplots_adjust(left=.225,right=.96,bottom=.17,top=.79,wspace=1.1)
    for a,scale in zip(axs,['logit','absolute']):
        z=c[c.scale.eq(scale)&c.test_status.eq('ok')&c.fit_status.eq('ok')].sort_values(['p_replicate','test_p']).head(10)
        a.set_title('Log odds' if scale=='logit' else 'Absolute risk',loc='left',weight='bold',pad=10)
        if not len(z):
            a.text(.5,.5,'Insufficient support',ha='center',transform=a.transAxes)
            continue
        y=np.arange(len(z))
        for off,name,color in [(-.13,'fit_p',blue),(.13,'test_p',orange)]:
            a.scatter(-np.log10(np.maximum(1e-300,z[name])),y+off,c=color,s=28,label=name.split('_')[0])
        a.set_yticks(y,[shorten(k,width=38,placeholder='…')+('  *' if q<.05 else '') for k,q in zip(z.term_label.str.replace('*',' × ',regex=False),z.replicate_q)],fontsize=8)
        a.invert_yaxis();a.grid(axis='x',alpha=.15);a.set_xlabel('−log10 P')
    fig.text(.025,.93,'Two- and three-way interaction screen',weight='bold',fontsize=15)
    fig.text(.025,.865,'Blue    Development       /       Orange    Held-out test       /       *    Directional replication q < 0.05',color=deep,fontsize=9)
    fig.text(.025,.045,'Top ten per scale by conjunction P. Global adjustment covers all requested terms and both scales. These tests do not estimate intervention effects.',fontsize=8.5)
    return fig

def routes(v,y):
    u=v[v.Y==y].sort_values('p').groupby('pillar',sort=False).head(2).nsmallest(9,'p')
    f,a=plt.subplots(figsize=(11.5,max(3.4,len(u)*.43+1.8)))
    f.subplots_adjust(left=.51,right=.88,top=.8,bottom=.19)
    a.set_yticks(range(len(u)),[r.pillar+'    /    '+shorten(r.pathway,width=56,placeholder='…') for r in u.itertuples()],fontsize=8.8)
    vals=-np.log10(np.maximum(1e-300,u.p))
    a.barh(range(len(u)),vals,color=np.where(u.global_q<.05,teal,muted),height=.6)
    a.invert_yaxis();a.set_xlabel('−log10 enrichment P')
    for i,v in enumerate(u.itertuples()):
        a.text(1.025,i,f'{int(v.k)}/{int(v.K)}    {v.fold:.2f}×',transform=a.get_yaxis_transform(),va='center',fontsize=8.5)
    f.text(.025,.915,'Protein pathways in the '+y+' cohort',fontsize=14,weight='bold')
    f.text(.025,.854,'Discovery associations    /    teal indicates global q < 0.05    /    right margin shows hits, measured members and enrichment',fontsize=9)
    f.text(.025,.03,'At most two terms per pillar, ranked by unadjusted P. Disease labels were not used to find enriched pathways. Reactome, human pathways.',fontsize=8.5)
    return f

def add(read,save,order,names,out):
    texts=[]
    six=read('six_models');contrast=read('six_contrasts')
    if len(six) and order:
        save(comparison(six.query("measure=='AUC'"),contrast,order,names),'Fig1','Model comparisons',
             {'Six':six,'Paired':contrast,**({'Projection':read('mean_projection')} if 'M4' in set(six.id) else {}),'ROC':read('six_ROC')})
        roi=read('six_ROC');cv=[k for k in CV if k in order] or order[:3]
        fig,ax=plt.subplots(1,len(cv),figsize=(4*len(cv),4.65),squeeze=False)
        fig.subplots_adjust(top=.84,bottom=.26,wspace=.29,left=.1 if len(cv)>1 else .18)
        for a,y in zip(ax.flat,cv):
            a.plot([0,1],[0,1],ls=':',c=muted)
            for k,c,l in zip(CODES,COLORS,LAB):
                r=roi[(roi.Y==y)&(roi.id==k)]
                if len(r):a.plot(r.FPR,r.TPR,lw=1.6,c=c,label=k+'   '+format(r.AUC.iloc[0],'.3f'))
            a.set(xlabel='False-positive rate',ylabel='True-positive rate',xlim=(0,1),ylim=(0,1.01))
            a.legend(loc='lower right',fontsize=7,frameon=False)
            a.set_title(y,loc='left',weight='bold')
        fig.text(.06,.935,'Held-out ROC curves',weight='bold',fontsize=13)
        labels=[k+'   '+s for k,s in zip(CODES,LAB) if k in set(roi.id)]
        for j in range(0,len(labels),2):
            fig.text(.04,.145-.045*(j//2),'    /    '.join(labels[j:j+2]),fontsize=8)
        save(fig,'Fig1_ROC','ROC curves',{'ROC':roi,'Six':six})
        v=six[six.id.eq('M6')&six.measure.eq('AUC')]
        texts+=['## Prespecified model comparisons',f'Adjusted selected model AUC > 0.80 in {sum(v.AUC>.8)}/{len(v)} diseases. Lower 95% bound > 0.80 in {sum(v.lower_above_080.astype(str).eq("True"))}/{len(v)}. Compare M6 against M3 to hold covariates and PGS constant.']
    inter=read('interaction_screen')
    if len(inter):
        save(focus(inter),'Fig5','Interaction screen',{'All_terms':inter,'Excess':read('interaction_excess'),'Previous_joint':read('interaction_joint')})
        texts+=['## Interaction screening',f'{sum(inter.replicate_q<.05)} of {len(inter)} terms passed directional conjunction FDR. Repeated analysis on the same YGB test set is exploratory.']
    paths=read('pillar_pathways')
    if len(paths):
        y='cvd_cad' if 'cvd_cad' in set(paths.Y) else paths.Y.iloc[0]
        save(routes(paths,y),'Fig6','Pathways and validation',{'Top_terms':paths.nsmallest(1000,'p'),
            'Universe':read('pillar_tests'),'Validation':read('pathway_validation'),'Small_modules':read('pathway_agreement'),
            'Mapping':read('pathway_mapping')})
        texts+=['## Reactome',f'{sum(paths.global_q<.05)} discovery enrichments out of {read("pillar_tests").total.sum()} tests. See pathway_validation.csv for independent family scores within YGB. Enrichment does not establish mediation.']
    marker=read('marker_residual');clean=read('protein_adjustment')
    if len(marker) or len(read('module_ablations')):
        workbook(out/'Explainers.xlsx',{'Proteins':marker,'pPGS':clean,'Pillar_alignment':read('protein_alignment'),
          'Ablations':read('module_ablations'),'Pathway_validation':read('pathway_validation'),'Mapping':read('pathway_mapping')})
        texts+=['## Protein score conditioning',f'{sum(clean.status.eq("ok")) if len(clean) else 0} protein–endpoint rows support paired analyses. No measured protein enters M1–M6.']
    walk=read('protein_crosswalk')
    if len(walk):
        import linkage
        fig=linkage.plot(walk,'cvd_cad')
        if fig is not None:
            fixed=walk[walk.protein.isin(['LAMP3','CXCL17','WFDC2'])]
            save(fig,'Fig7','Genetic and exposure associations',{'Candidates':fixed,
                'YS_links':walk.loc[walk.module.notna()],'Adjustment':clean})
    return texts

