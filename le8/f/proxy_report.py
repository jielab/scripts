"""Dynamic displays and numeric source data. This module never fits a model."""
import numpy as np
import pandas as pd
from pqtl_report import workbook,plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import PathPatch
from matplotlib.path import Path
from pathway import symbol
from html import escape

C=['#127a78','#d85834','#5859ad','#d89916','#3586b2','#9c4e77']
W='white'
theme={'font.family':'DejaVu Sans','font.size':8,'axes.labelcolor':'black','text.color':'black',
       'axes.titlecolor':'black','axes.titleweight':'bold','axes.titlesize':9,'xtick.color':'black',
       'ytick.color':'black','axes.spines.top':False,'axes.spines.right':False,
       'axes.linewidth':.6,'pdf.fonttype':42,'svg.fonttype':'none','legend.frameon':False}
book=[
('Design','For each disease, families with split codes 0–299 discover modules. Disjoint codes 300–599 estimate transfer weights. Codes 800–999 are held out. The clinical reference uses the existing training and calibration partitions.'),
('Assignment','Pairs share LE8 total, sex, five-year age band and disease-PGS stratum. One person per family. Only the order of the two samples is predicted. Equal totals imply 50% for the mean. Half credit for ties. The null uses an exact two-sided sign test among non-ties.'),
('Controls','NS uses unsupervised selection and clustering. YS_blind uses YS features but clusters on molecular covariance. YSP samples the unsupervised complement where supported. Behaviour sensitivity residualizes the targets on all four physiology scores as well.'),
('Comparison','Paired differences in accuracy. Wald inference across independent pairs. Reported intervals condition on the discovery models. Sparse contrasts have no precision estimates.'),
('Genetics','COJO can overlap the evaluation cohort. Discovery R² is squared correlation on observed pairs after training scaling and clipping. Predictive R² uses frozen slopes and discovery means. Neither is the standalone raw-scale NG estimate.'),
('Fixed and rebuilt','Fixed panels subtract the discovery-fitted protein PGS with unchanged raw loadings. Protected first projects out covariates and the disease PGS from the protein PGS. High uses screened proteins with discovery R² ≥ 0.20. Rebuilt panels allow re-selection at equal budget.'),
('Changes','Gained and lost refer to the two-half pillar screen and its own tested universe. A change in significance is not a test of a difference. Delta signed tests use paired changes in residual covariance. Missing cells contribute the training mean in all arms.'),
('Axes','Discovery SVD of cross-covariance between predicted protein and metabolite modules. Positive observed covariance and both cross-predictions must survive in test. The joint p is the largest two-sided p, set to one if a sign fails. Remaining covariance uses profile residuals.'),
('Chain','Conjunction across three tests in the full window. Both assays must align with the predicted axes. The LE8-estimated direction must track risk residuals beyond the mean. The measured innovation must track residuals beyond the components. The maximum p tests their intersection. Even a positive chain does not establish mediation.'),
('Advantage','On the same all-pair sample, compare the risk difference with NS, blind clustering, two principal components of LE8 alone, and unrestricted centred LE8. Do not compare panel-specific large-gap subsets as paired estimates.'),
('Annotation','Module numbers have meaning only inside a fitted panel and disease. Annotation gives signed weights within each assay. Pathway overlap is a descriptive link to tested Reactome terms. Use pathway_validation.csv for the underlying tests.'),
('Transfer','Two composition directions per platform are learned without Y. Risk orientation is learned in separate families. Within each exact-total pair, only LE8 orders participants. Unrestricted uses the full seven-dimensional centred contrast. The large-gap cutoff is learned in the weight-fitting set.'),
('Transfer estimates','IPCW risk ratios and differences use disjoint-pair influence functions with fixed training weights. Outside proteomics excludes entire assayed families. The descriptive effect filter requires RR ≥1.5 and RD ≥0.10. All contrasts are retained. A positive finding requires independent replication.'),
('Time','Conditional windows from baseline use event-free survivors, fit-set censoring weights and independent calibration. Medical history is optional and omics never enter the risk regressions. The two decay time constants are 0.5 and 3 years. The blackout removes the most recent 365 days.'),
('Validation','The signed molecular moment is the mean product of a standardized module residual and IPCW-weighted outcome residual. Changes use the same individuals. Standard errors cluster by family. Transition is descriptive covariance with any new record among survivors. No causal mediation is identified.'),
('Multiplicity','BH q_across_requested adjusts each named test table over all requested diseases, tasks and panels. Sparse tests in emitted rows count as p=1. Cohorts overlap. Multiple outcomes are not independent replications.'),
('Reporting','CAD is primary. Axis order is frozen at discovery. R², PGS overlap, population transport and calibration require separate checks. Biological interpretation is hypothesis-generating.')]

def annotation(out,load):
    if load.empty:return pd.DataFrame()
    mem=pd.read_csv(out/'module_members.csv')
    if (out/'proxy_members.csv').exists():
        mem=pd.concat([mem,pd.read_csv(out/'proxy_members.csv')],ignore_index=True)
    mem['component']=pd.to_numeric(mem.module.str.rsplit('_',n=1).str[-1],errors='coerce')
    load=load.copy()
    load['source_panel']=np.where(load.platform.eq('met')&load.panel.ne('NS'),'YS',load.panel)
    load.loc[load.source_panel.eq('fixed_clean'),'source_panel']='fixed_raw'
    a=load.merge(mem.rename(columns={'panel':'source_panel'}),on=['Y','source_panel','component','platform'])
    a['coefficient']=a.weight*a.loading/a.get('module_residual_sd',1.)
    a['abs_weight']=abs(a.coefficient)
    a=a.sort_values('abs_weight',ascending=False)
    a['rank']=a.groupby(['Y','panel','axis','platform']).cumcount()+1
    return a

def links(out,a):
    f=out/'pathway_validation.csv'
    if not f.exists() or a.empty:return pd.DataFrame()
    v=pd.read_csv(f)
    if not {'Y','features','term','pillar','pathway'}<=set(v):return pd.DataFrame()
    rows=[]
    for y,g in a.query("platform=='prot' and rank<=10").groupby('Y'):
        for r in v[v.Y==y].itertuples():
            genes=set(str(r.features).split('|'))
            for (key,k),z in g.groupby(['panel','axis']):
                hit=genes&set(z.feature.map(symbol))
                if len(hit)>=2:
                    rows.append(dict(Y=y,panel=key,axis=k,term=r.term,pathway=r.pathway,pillar=r.pillar,
                        hits=len(hit),proteins='|'.join(sorted(hit)),validation_q=getattr(r,'q_across_requested',np.nan)))
    return pd.DataFrame(rows)

def save(fig,out,key):
    for ext in ['pdf','svg','png']:
        fig.savefig(out/(key+'.'+ext),dpi=330,bbox_inches='tight',pad_inches=.09)
    plt.close(fig)
    return key

def assignment(out,a):
    a=a.query("status=='ok' and panel in ['YS','NS','YS_blind','YSP','fixed_raw','fixed_clean','high_raw','high_clean','both','both_NS','both_raw','both_clean']")
    if a.empty:return
    g=a.pivot(index=['scope','panel'],columns='task',values='estimate')
    keys=[(s,k) for s in ['prot','met','joint'] for k in ['YS','YS_blind','NS','YSP','fixed_raw','fixed_clean','high_raw','high_clean','both','both_NS','both_raw','both_clean'] if (s,k) in g.index]
    g=g.loc[keys]*100
    fig,axes=plt.subplots(1,2,figsize=(7.5,3.65),layout='constrained',gridspec_kw={'width_ratios':[1.3,1]})
    ax,b=axes
    gx=np.arange(len(g))
    lab={'prot':'P','met':'M','joint':'P + M'}
    for j,task in enumerate(['composition','behaviour_given_physiology']):
        if task not in g:continue
        ax.bar(gx+(j-.5)*.39,g[task]-50,width=.38,color=C[j],label=['Full profile','Behaviour only'][j])
    ax.set_xticks(gx,[lab[s]+' · '+k.replace('_',' ') for s,k in keys],rotation=65,ha='right',fontsize=6.8)
    ax.axhline(0,lw=.5,color='black')
    ax.set_ylabel('Assignment accuracy above chance (pp)')
    ax.set_title('a   Identifying the matching sample',loc='left')
    ax.legend(fontsize=7,ncols=2,loc='lower left',bbox_to_anchor=(-.04,1.10))
    q=a.query("task=='composition' and panel in ['YS','both']").set_index('scope')
    if len(q):
        data=q[['wins','ties','losses']].div(q.n_pairs,axis=0)*100
        bot=np.zeros(len(q))
        for col,c in zip(data,['#188777','#e7d99a','#bb6378']):
            b.bar(np.arange(len(q)),data[col],bottom=bot,color=c,width=.65,label=col.capitalize())
            bot+=data[col].values
        b.set_xticks(np.arange(len(q)),[dict(prot='Protein',met='Metabolite',joint='Both')[s]+'\n'+str(int(n))+' pairs' for s,n in zip(q.index,q.n_pairs)],fontsize=7)
        b.set_ylabel('Pairs (%)')
        b.legend(ncols=3,fontsize=7,loc='lower left',bbox_to_anchor=(-.12,1.10))
        b.set_title('b   Supervised panels',loc='left')
    else:b.axis('off')
    return save(fig,out,'Fig_Plasma')

def shift(out,a):
    a=a.query("status=='ok'")
    if a.empty or 'clean_strength' not in a:return
    fig,(b,c)=plt.subplots(1,2,figsize=(7.45,3.28),layout='constrained')
    vmax=max(.001,abs(a.clean_strength-a.raw_strength).max())
    sc=b.scatter(a.discovery_R2*100,a.test_predictive_R2*100,c=a.clean_strength-a.raw_strength,
         cmap='coolwarm',vmin=-vmax,vmax=vmax,s=17,alpha=.8,edgecolors='none')
    lim=100*a.discovery_R2.max()*1.03
    b.plot([0,lim],[0,lim],ls=':',lw=.8,color='black')
    b.axvline(20,lw=.6,color='grey',ls='--')
    b.set(xlabel='Discovery R² (%)',ylabel='Test predictive R² (%)')
    b.set_title('a   Protein-specific genetic scores',loc='left')
    fig.colorbar(sc,ax=b,location='bottom',aspect=33,shrink=.83,pad=.03,label='Change in screen strength')
    for k,col in zip(['neither','retained','lost','gained'],['#cbced6',C[2],C[1],C[0]]):
        q=a[a.change==k]
        if len(q):c.scatter(q.raw_strength,q.clean_strength,s=17,alpha=.77,color=col,label=f'{k.capitalize()} ({len(q):,})',linewidths=0)
    top=max(a.raw_strength.max(),a.clean_strength.max(),.03)*1.04
    c.plot([0,top],[0,top],ls=':',lw=.8,color='black')
    c.set(xlabel='Original protein',ylabel='After PGS subtraction')
    c.set_title('b   Replicated pillar associations',loc='left')
    c.legend(fontsize=7,loc='upper left')
    return save(fig,out,'Fig_Genetic')

def map_axes(out,a,pillars):
    g=a.query("panel=='YS' and rank<=4").copy()
    if g.empty:return
    n=int(g.axis.max())
    fig,ax=plt.subplots(figsize=(7.6,1.48*n+.56))
    ax.set_xlim(0,1);ax.set_ylim(-.5,n+.05);ax.axis('off')
    for x,lab in zip([.012,.345,.655,.985],['LE8 deficits','Protein','Shared axis','Metabolite']):
        ax.text(x,n-.14,lab,ha='right' if x>.8 else 'left',fontweight='bold',fontsize=9)
    for k in range(1,n+1):
        y=n-k+.13
        q=pillars.query("panel=='YS' and axis==@k").copy()
        q=q.sort_values('discovery_r_deficit',key=abs,ascending=False).head(4)
        for level in ['deficit','prot','met']:
            df=q if level=='deficit' else g[(g.platform==level)&(g.axis==k)]
            values=df['discovery_r_deficit' if level=='deficit' else 'coefficient']
            names=df['pillar' if level=='deficit' else 'feature']
            for j,(label,w) in enumerate(zip(names,values)):
                if not np.isfinite(w):continue
                y0=y+.30-.20*j
                pos={'deficit':.14,'prot':.47,'met':.84}[level]
                x0=.715 if level!='deficit' else .305
                path=Path([(pos,y0),(.6*pos+.4*x0,y0),(.4*pos+.6*x0,y),(x0,y)],[1,4,4,4])
                ax.add_patch(PathPatch(path,facecolor='none',lw=.6+3*abs(w)/max(1e-8,values.abs().max()),
                            edgecolor=C[0] if w>=0 else C[1],alpha=.75))
                name=str(label).replace('prot.','').replace('met.','')
                ax.text(pos+(.01 if level=='met' else -.01),y0,name,va='center',ha='left' if level=='met' else 'right',fontsize=7)
        ax.scatter([.305,.715],[y,y],s=375,c=C[2],zorder=3)
        ax.text(.305,y,str(k),color=W,fontsize=9,fontweight='bold',ha='center',va='center')
        ax.text(.715,y,str(k),color=W,fontsize=9,fontweight='bold',ha='center',va='center')
    ax.text(.01,-.475,'Teal, positive    •    Orange, negative    •    Width scales within each column and axis. Connections describe loadings.',fontsize=7)
    return save(fig,out,'Fig_Axes')

def timing(out,a):
    a=a[a.status=='ok']
    if a.empty or 'AUC' not in a:return
    a=a.assign(period=[f'{l:g}–{h:g}' for l,h in zip(a.start_year,a.end_year)])
    t=a.pivot(index='model',columns='period',values='AUC')
    names=[n for n in ['mean','profile','frozen','count','blackout','decay','dual'] if n in t.index]
    t=t.loc[names]
    fig,ax=plt.subplots(figsize=(5.8,1.25+.36*len(t)),layout='constrained')
    ax.imshow(t,aspect='auto',cmap=LinearSegmentedColormap.from_list('sea',['#f6e1c6','#f8f8f8','#52b6b1']))
    ax.set_xticks(range(len(t.columns)),t.columns)
    ax.set_yticks(range(len(t)),['LE8 mean','LE8 components']+[{'frozen':'Frozen history','count':'Counts','blackout':'365-day blackout','decay':'Slow decay','dual':'Dual decay'}[n] for n in names[2:]] if names[:2]==['mean','profile'] else names)
    for (i,j),x in np.ndenumerate(t.to_numpy()):
        if np.isfinite(x):ax.text(j,i,f'{x:.3f}',ha='center',va='center')
    ax.set_xlabel('Years since baseline')
    ax.set_title('Held-out discrimination within each risk set',loc='left')
    return save(fig,out,'Fig_Landmarks')

def joint(data,a):
    # Frozen primary window. Missing tests remain in the multiplicity denominator.
    from metrics import bh
    if 'proxy_axes' not in data or a.empty:return pd.DataFrame()
    tests=data.get('flux_molecular',pd.DataFrame())
    pillars=data['proxy_pillars']
    records=[]
    for r in data['proxy_axes'].itertuples():
        key=r.panel+'_axis'+str(r.axis)
        row=dict(Y=r.Y,panel=r.panel,axis=r.axis,p_alignment=r.p,paired_n=r.n_test)
        for label,src,col,w in [('proteins',a[a.platform=='prot'],'feature','abs_weight'),
                               ('metabolites',a[a.platform=='met'],'feature','abs_weight'),
                               ('pillars',pillars,'pillar','discovery_r_deficit')]:
            t=src[(src.Y==r.Y)&(src.panel==r.panel)&(src.axis==r.axis)]
            row[label]='|'.join(t.sort_values(w,key=abs,ascending=False)[col].head(5).astype(str))
        if len(tests):
            t=tests[(tests.Y==r.Y)&(tests.scope=='joint')&(tests.contrast=='residual')]
            if len(t):
                periods=data['flux_windows']
                periods=periods[periods.Y==r.Y]
                window=t[(t.start_year==periods.start_year.min())&(t.end_year==periods.end_year.max())]
                for model,k,label in [('mean',key+'_distal','distal'),('profile',key,'residual')]:
                    z=window[(window.panel==k)&(window.model==model)]
                    if len(z)!=1:continue
                    z=z.iloc[0]
                    row.update(start_year=z.start_year,end_year=z.end_year,n=z.n,events=z.events)
                    row[label+'_moment']=z.moment
                    row[label+'_se']=z.se
                    row[label+'_p']=z.p
        ps=[row.get(k,np.nan) for k in ('p_alignment','distal_p','residual_p')]
        row.update(status='ok' if np.isfinite(ps).all() else 'incomplete',
                   p=max(ps) if np.isfinite(ps).all() else np.nan)
        records.append(row)
    table=pd.DataFrame(records)
    table['q_across_requested']=bh(table.p.fillna(1))
    return table

def export(out,tables_only=False):
    data={f.stem:pd.read_csv(f,low_memory=False) for pref in ('proxy','flux') for f in sorted(out.glob(pref+'_*.csv'))}
    if not data:return
    for key in ('proxy_pathways','proxy_chain','proxy_annotation'):data.pop(key,None)
    a=annotation(out,data.get('proxy_loadings',pd.DataFrame()))
    for key,df in [('proxy_annotation',a),('proxy_pathways',links(out,a)),('proxy_chain',joint(data,a))]:
        if len(df):
            df.to_csv(out/(key+'.csv'),index=False)
            data[key]=df
    if tables_only:return
    tables={'Guide':pd.DataFrame(book,columns=['Topic','Interpretation'])}
    for k,v in data.items():
        tables[k]=v
    workbook(out/'Proxy.xlsx',tables)
    figs=[]
    def cad(k):
        if k not in data:return pd.DataFrame()
        return data[k][data[k].Y=='cvd_cad']
    with plt.rc_context(theme):
        for key,fn in [('proxy_assignment',assignment),('proxy_genetics',shift),('proxy_annotation',map_axes),('flux_prediction',timing)]:
            if not cad(key).empty:
                name=fn(out,cad(key),cad('proxy_pillars')) if fn==map_axes else fn(out,cad(key))
                if name:figs.append(name)
    lines=['## Molecular profiles and landmark validation','Proxy.xlsx contains all tested panels and outcomes.']
    v=cad('proxy_assignment')
    if len(v):
        for r in v.query("task=='composition' and status=='ok' and panel in ['YS','both']").itertuples():
            lines.append(f'CAD {r.scope}, {r.n_pairs:,} independent pairs, assignment {r.estimate:.1%} (95% CI {r.lower:.1%} to {r.upper:.1%}). Chance is 50%.')
    v=cad('proxy_transfer')
    if 'effect_filter' in v and v.panel.eq('prot_YS').any():
        focus=v[(v.effect_filter==True)&(v.q_across_requested<.05)&(v.panel=='prot_YS')&(v['sample']=='outside_proteomics')]
        for r in focus.itertuples():
            lines.append(f'CAD {r.stratum} outside proteomics, RR {r.RR:.2f}, absolute difference {100*r.RD:.1f} percentage points. See all paired contrasts and intervals in Proxy.xlsx.')
        subset=v[(v.panel=='prot_YS')&(v['sample']=='outside_proteomics')&v.status.eq('ok')]
        if subset.empty:lines.append('Insufficient support for CAD transfer outside the proteomics sample.')
        elif focus.empty:lines.append('No highlighted CAD contrast met both effect thresholds and the adjusted significance criterion for protein-guided transfer outside proteomics.')
    v=cad('proxy_chain')
    if len(v):
        for r in v.query("panel=='YS'").itertuples():
            flag=f'conjunction q={r.q_across_requested:.3g}' if r.status=='ok' else 'incomplete outcome support'
            lines.append(f'CAD shared axis {r.axis}, {flag}. Leading proteins {r.proteins.replace("|",", ")}. Leading metabolites {r.metabolites.replace("|",", ")}.')
    v=cad('flux_input')
    if len(v):lines.append('CAD event history mode is '+str(v.iloc[0].status)+'.')
    with (out/'Results.md').open('a') as f:f.write('\n'+'\n\n'.join(lines)+'\n')
    html=out/'index.html'
    section='<h2>Molecular profiles and landmark validation</h2><a href="Proxy.xlsx">Proxy.xlsx</a>'+''.join('<p>'+escape(t)+'</p>' for t in lines[1:])
    for k in figs:section+=f'<p><a href="{k}.pdf">PDF</a> · <a href="{k}.svg">SVG</a></p><img src="{k}.svg">'
    s=html.read_text()
    html.write_text(s+section)
