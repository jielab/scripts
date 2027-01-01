"""Flat, deidentified NCR display files generated from completed aggregate tables."""
import numpy as np, pandas as pd
from html import escape
from pqtl_report import workbook,plt,teal,blue,deep,orange,muted
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D

DISEASES=dict(cvd_cad='Coronary artery disease',cvd_afib='Atrial fibrillation',stroke_i='Ischaemic stroke',
    ad='Alzheimer disease',asthma='Asthma',bip='Bipolar disorder',ca_breast='Breast cancer',
    ca_prostate='Prostate cancer',cd='Crohn disease',dementia='Dementia',gout='Gout',
    mdd='Major depression',poag='Open-angle glaucoma',ra='Rheumatoid arthritis',t2dm='Type 2 diabetes',uc='Ulcerative colitis')
CV=['cvd_cad','cvd_afib','stroke_i']
short=dict(zip(CV,['CAD','AF','Stroke']))
COMP=['diet','pa','smoke','sleep','bmi','nonhdl','hba1c','bp']
labels=['Diet','Activity','Nicotine','Sleep','BMI','Lipids','Glucose','BP']
seq=LinearSegmentedColormap.from_list('seq',['#f4f7f5','#9ad1c6','#006255'])
div=LinearSegmentedColormap.from_list('div',['#AC441A','#F6C19F','#fafafa','#90CBCC','#00616B'])

def title(ax,s):
    ax.set_title(s,loc='left',fontsize=10,fontweight='bold',color=deep,pad=11)
def matrix(a,z,row,col,cap=1,signed=True,fmt='.2f'):
    v=np.asarray(z,float)
    a.imshow(v,aspect='auto',cmap=div if signed else seq,vmin=-cap if signed else 0,vmax=cap)
    a.set_xticks(range(len(col)),col);a.set_yticks(range(len(row)),row)
    a.tick_params(length=0,pad=5)
    for spine in a.spines.values():spine.set_visible(False)
    for i,j in np.ndindex(v.shape):
        r=v[i,j]
        s=format(r,fmt) if np.isfinite(r) else '–'
        a.text(j,i,s,ha='center',va='center',fontsize=7.2,color='white' if abs(r)>.70*cap else deep)
def key(a,info):
    a.legend(handles=[Line2D([],[],marker='o',color=c,label=n,ls='',markersize=5) for c,n in info],
             loc='upper center',bbox_to_anchor=(.5,-.14),ncol=min(3,len(info)),frameon=False,handlelength=.8,columnspacing=.9)
def grid(a,axis='x'):
    a.grid(axis=axis,color='#e2e8ed',lw=.6);a.set_axisbelow(True)
def create(src,out):
    out.mkdir(exist_ok=True,parents=True)
    plt.rcParams.update({'font.size':8,'font.family':'DejaVu Sans','axes.labelcolor':deep,'text.color':deep,'axes.edgecolor':'#B3C0C7',
        'xtick.color':deep,'ytick.color':deep,'xtick.major.size':2,'ytick.major.size':0,'axes.spines.top':False,
        'axes.spines.right':False,'axes.spines.left':False,'pdf.fonttype':42,'svg.fonttype':'none','axes.linewidth':.7})
    def read(name):
        f=src/(name+'.csv')
        if not f.exists() and (src/(name+'.csv.gz')).exists():f=src/(name+'.csv.gz')
        if not f.exists():return pd.DataFrame()
        try:return pd.read_csv(f)
        except pd.errors.EmptyDataError:return pd.DataFrame()
    overview=read('overview')
    table=read('risk_test')
    v=overview[overview.test_AUC.notna()].set_index('Y') if 'test_AUC' in overview else pd.DataFrame()
    order=[k for k in CV if k in v.index]+sorted([k for k in v.index if k not in CV],key=lambda k:-v.loc[k,'delta_AUC'])
    v=v.reindex(order);cv=[k for k in CV if k in order];names=[short[k] for k in cv]
    rec=read('paired_recovery');paths=read('group_paths');members=read('module_members')
    match=read('matched_profiles');design=read('design');art=[]
    if 'p' in match and 'supported_strata' not in match:
        match=match.drop(columns=['p','lower','upper','q','q_across_requested'],errors='ignore')
    import ncr
    with plt.rc_context():
        plates=ncr.publish(out)
    article=all('NCR_Fig'+str(i) in plates for i in range(1,6))
    def save(fig,k,name,tables):
        if article:
            plt.close(fig)
            workbook(out/('Audit_'+k+'.out.xlsx'),tables)
            return
        for ext in ['pdf','svg','png']:fig.savefig(out/(k+'.'+ext),dpi=340,bbox_inches='tight',pad_inches=.10)
        plt.close(fig)
        workbook(out/(k+'.out.xlsx'),tables)
        art.append((k,name))
    def frame(d):return d[d.Y.isin(cv)] if 'Y' in d else d
    def cad(d):return d[d.Y=='cvd_cad'] if 'Y' in d else d
    def panel(d):return d[d.module.str.fullmatch('YS_[0-9]+',na=False)] if 'module' in d else d.iloc[:0]
    if len(order):
        fig,(a,b)=plt.subplots(1,2,figsize=(8.7,max(3.1,.31*len(order)+1.35)),layout='constrained')
        y=np.arange(len(order))[::-1];ids=[DISEASES.get(i,i) for i in order]
        for ax in (a,b):
            grid(ax);ax.set_yticks(y,ids if ax==a else []);ax.set_ylim(-.65,len(y)-.35)
            if cv:ax.axhspan(len(y)-len(cv)-.45,len(y)-.35,color='#eaf4f1',zorder=-3)
        a.hlines(y,v.equal_pgs_AUC,v.test_AUC,color=muted,lw=2.2)
        a.scatter(v.equal_pgs_AUC,y,c=blue,s=22,zorder=3)
        a.scatter(v.test_AUC,y,c=teal,s=25,zorder=3)
        a.set_xlabel('Held-out AUC');title(a,'a   Disease discrimination')
        key(a,[(blue,'Mean + PGS'),(teal,'Components + PGS')])
        adj=read('risk_contrasts')
        z=adj[adj.reference.eq('adj_equal_pgs')].copy()
        z=z.merge(v[['adjusted_winner']].reset_index(),on='Y')
        z=z[z.model.eq('adj_'+z.adjusted_winner)].set_index('Y').reindex(order)
        b.axvline(0,color=deep,lw=.8)
        for h,r,c in [(.13,v,teal),(-.13,z,orange)]:
            b.hlines(y+h,r['lower' if h<0 else 'delta_AUC_low'],r['upper' if h<0 else 'delta_AUC_high'],lw=1.25,color=c)
            b.scatter(r.delta_AUC,y+h,c=c,s=16,zorder=3)
        b.set_xlabel('Paired AUC difference (95% CI)');title(b,'b   Gain over the mean with the same PGS')
        key(b,[(teal,'Core'),(orange,'With covariates')])
        save(fig,'Fig1_baseline' if len(read('six_models')) else 'Fig1','Disease discrimination',{'Overview':overview,'Test':table,'Contrasts':adj,'Partitions':read('partitions')})
    within=frame(read('within_score_auc'));comp=frame(read('within_score_composition'))
    if cv and len(within) and 'RD' in comp:
        fig,axs=plt.subplots(2,2,figsize=(8.8,6.35),height_ratios=[1.3,1],layout='constrained')
        a,b,c,e=axs.ravel()
        lookup={'fail_one':'≥1 zero','fail_two':'≥2 zeros','weakest':'Weakest','graded_penalty':'Graded','weighted':'Weighted','components':'Separate','additive':'Additive','boost_deep':'Boosted'}
        r=frame(table).pivot(index='model',columns='Y',values='AUC').reindex(columns=cv)
        z=r.reindex(list(lookup))-r.loc['equal_pgs']
        matrix(a,z,list(lookup.values()),names,.055,True,'.3f');title(a,'a   AUC change by scoring rule')
        w=frame(read('weights'));w=w[w.scope=='core'].pivot(index='component',columns='Y',values='weight')
        matrix(b,100*w.reindex(index=COMP,columns=cv),labels,names,38,False,'.1f');title(b,'b   Learned component weights (%)')
        for ax,data,field,groups,col,leg in [(c,within,'restrict_to',['total','total_sex_age5_ownPGS'],'delta_AUC',['Total','Total + bands']),
                (e,comp,'contrast',['any_zero_vs_none','two_zero_vs_none'],'RD',['≥1 zero','≥2 zeros'])]:
            y=np.arange(len(cv))[::-1]
            grid(ax);ax.axvline(0,color=deep,lw=.8)
            for j,t in enumerate(groups):
                m=data[data[field]==t].set_index('Y').reindex(cv)
                xx=y+.13-j*.26;scale=1 if ax==c else 100;cl=[teal,orange][j]
                ax.hlines(xx,m.lower*scale,m.upper*scale,color=cl);ax.scatter(m[col]*scale,xx,color=cl,s=19)
            ax.set_yticks(y,names);ax.set_ylim(-.52,len(cv)-.48)
            key(ax,[(teal,leg[0]),(orange,leg[1])])
        title(c,'c   Discrimination at the same total');title(e,'d   Risk difference versus no zero')
        c.set_xlabel('Paired AUC difference (95% CI)');e.set_xlabel('Percentage points (95% CI)')
        save(fig,'Fig2','Score composition and non-compensation',{'AUC':frame(table),'Weights':read('weights'),'Within_AUC':within,'Composition':comp,'All_pairs':read('equal_score_strata')})
    pillar=read('pillar_recovery');proxy=read('proxy_fidelity')
    if len(cad(pillar)) and len(rec) and len(cad(proxy)):
        fig,axs=plt.subplots(2,2,figsize=(8.7,6.65),layout='constrained')
        for j,(pl,lab) in enumerate([('prot','Proteins'),('met','Metabolites')]):
            a,b=axs[:,j];z=cad(pillar)
            z=z[(z.family=='single')&(z.platform==pl)].pivot(index='pillar',columns='panel',values='r2').reindex(COMP)
            if 'NS' not in z or 'YS' not in z:
                a.axis('off');b.axis('off');continue
            y=np.arange(len(COMP))[::-1]
            a.hlines(y,z.NS,z.YS,color=muted,lw=2)
            for k,color in [('NS',blue),('YS',teal)]:a.scatter(z[k],y,color=color,s=21,zorder=3)
            a.set_yticks(y,labels);grid(a);a.set_xlabel('Held-out R² for each component');a.set_xlim(min(-.01,z[['NS','YS']].min().min()-.01),max(.75,z[['NS','YS']].max().max()+.03))
            title(a,'ab'[j]+'   '+lab+' recover health components');key(a,[(blue,'Unsupervised'),(teal,'Pillar-guided')])
            z=panel(cad(proxy));z=z[z.platform==pl].sort_values('module');y=np.arange(len(z))[::-1]
            b.barh(y+.16,z.distal_to_module_test_R2,.28,color=teal)
            b.barh(y-.16,z.mean_pgs_to_module_R2,.28,color=blue)
            b.set_yticks(y,[lab[0]+v.split('_')[1] for v in z.module])
            b.set_xlabel('Held-out R² for each module');grid(b)
            title(b,'cd'[j]+'   Recovery of '+('protein' if not j else 'metabolic')+' modules')
            key(b,[(blue,'Mean + PGS'),(teal,'Components + PGS')])
        save(fig,'Fig3','Two directions of molecular recovery for CAD',{'Pillars':cad(pillar),'Modules':cad(proxy),'Matched_recovery':cad(rec),'Design':design,'Within_score':cad(read('profile_modules'))})
    x=cad(read('cross_platform'));z=panel(cad(paths));m=panel(cad(match))
    if len(x) and len(z) and set(z.platform)=={'prot','met'} and 'panel' in x and x.panel.eq('YS').any():
        fig,axs=plt.subplots(2,2,figsize=(9,7.15),height_ratios=[1.28,1],layout='constrained')
        for j,pl in enumerate(['prot','met']):
            a=axs[0,j];v=z[z.platform==pl].pivot(index='pillar',columns='module',values='validation_alignment').reindex(COMP+['cvd_cad.pgs'])
            matrix(a,v,labels+['CAD PGS'],[('P' if not j else 'M')+k.split('_')[-1] for k in v],.85)
            title(a,'ab'[j]+'   '+['Protein','Metabolic'][j]+' module alignment')
        a,b=axs[1]
        u=x[x.panel=='YS'].pivot(index='protein_module',columns='metabolite_module',values='measured_r')
        matrix(a,u,['P'+k.split('_')[-1] for k in u.index],['M'+k.split('_')[-1] for k in u],.55)
        title(a,'c   Correlations across assays')
        h=m[(m.contrast=='PA100_smoker_vs_BMI0_sleep100')&(m.platform=='met')].sort_values('module') if len(m) else m
        if len(h):
            y=np.arange(len(h))[::-1];b.barh(y,h.difference_sd,color=np.where(h.difference_sd<0,orange,teal),height=.59)
            b.set_yticks(y,['M'+k.split('_')[-1] for k in h.module]);grid(b);b.axvline(0,color=deep,lw=.7)
            b.set_xlabel('Mean difference (module s.d.)')
            title(b,'d   Activity and smoking versus BMI and sleep')
        else:
            b.axis('off');b.text(.05,.5,'Insufficient matched support')
        save(fig,'Fig4','CAD module alignment and matched exposure profiles',{'Alignment':z,'Cross_platform':x,'Matched':cad(match),
            'Members':cad(members),'Risk_residual':cad(read('module_risk_residual'))})
    v=overview.set_index("Y").reindex(order)
    strata=frame(read('validation_strata'))
    if cv and len(strata):
        fig,axes=plt.subplots(1,len(cv),figsize=(3.15*len(cv),3.2),layout='constrained',squeeze=False)
        for i,k in enumerate(cv):
            a=axes[0,i];t=strata[(strata.Y==k)&(strata.stratum=='decile')]
            lim=100*t[['predicted','observed']].max().max()*1.05
            if not np.isfinite(lim) or lim<=0:a.axis('off');continue
            a.plot([0,lim],[0,lim],ls='--',lw=.7,color=deep)
            for name,color in [('equal_pgs',blue),(v.loc[k,'winner'],teal),('adj_'+v.loc[k,'adjusted_winner'],orange)]:
                r=t[t.model==name].sort_values('predicted')
                a.plot(r.predicted*100,r.observed*100,'o-',lw=1,ms=3,color=color)
            a.set_xlim(0,lim);a.set_ylim(0,lim);a.set_xlabel('Predicted risk (%)');grid(a,'both')
            if i==0:a.set_ylabel('Observed risk (%)')
            title(a,chr(97+i)+'   '+short[k]);key(a,[(blue,'Mean'),(teal,'Core'),(orange,'Adjusted')])
        save(fig,'Figs1','Calibration by risk decile',{'Calibration':strata,'Test':frame(table)})
    if len(rec) and len(order):
        z=rec[(rec.panel=='YS')&(rec.reference=='NS')&(rec.family=='single')];y=np.arange(len(order))[::-1]
        fig,axes=plt.subplots(1,2,figsize=(8.5,max(3,.28*len(y)+1)),layout='constrained')
        for j,pl in enumerate(['prot','met']):
            ax=axes[j];t=z[z.platform==pl].set_index('Y').reindex(order)
            ax.hlines(y,t.lower,t.upper,lw=1.2,color=teal);ax.scatter(t.mean_delta_R2,y,s=15,color=teal)
            ax.set_yticks(y,ids if not j else []);grid(ax)
            title(ax,['a   Protein modules','b   Metabolic modules'][j]);ax.set_xlabel('Mean difference in R² (95% CI)')
        save(fig,'Figs2','Recovery across disease cohorts',{'Paired':rec,'Modules':proxy,'Coverage':read('omics_status')})
    import displays
    extensions=displays.add(read,save,order,[DISEASES.get(k,k) for k in order],out)
    art.sort(key=lambda item:item[0])
    workbook(out/'Tables.xlsx',{'Overview':overview,'Six_models':read('six_models'),**({'M4_inputs':read('mean_projection')} if len(read('mean_projection')) else {}),'Six_deltas':read('six_contrasts'),
        'Screens':read('interaction_screen'),'Validation':read('pathway_validation'),'Eligibility':read('cohort'),'Definitions':read('endpoint_source'),
            'Partitions':read('partitions'),'Assay_design':design,'Coverage':read('omics_status'),'Performance':table,
            'Comparisons':read('risk_contrasts'),'Weights':read('weights'),'Continuous':read('continuous_test'),
            'Within_AUC':read('within_score_auc'),'Within_risk':read('within_score_composition'),'Interaction_blocks':read('interaction_joint'),
            'Interaction_terms':read('interaction_tests'),'Absolute':read('interaction_absolute'),'Adjusted':read('interaction_adjusted'),
            'PGS':read('pgs_audit'),'Recovery':read('explanation'),'Paired_recovery':rec,'Residual':read('module_risk_residual'),
            'Cross_platform':read('cross_platform'),'YS_members':panel(members),'YS_paths':panel(paths),'Matched':match})
    warnings=[]
    if 'M4_status' in overview and overview.M4_status.ne('not_requested').any():
        missing=int(overview.M4_status.eq('unavailable_component_pgs').sum())
        warnings.append('Exploratory M4 removes the fit-set linear contribution of each component’s own PGS before averaging. The primary paired comparison is M6 versus M3.')
        if overview.M4_status.eq("needs_refit").any():
            warnings.append("Legacy M4 results were excluded. Refit on individual data with eight component scores to estimate M4.")
        if missing:
            warnings.append(f'M4 unavailable for {missing} traits. See mean_projection.csv for input coverage and reasons.')
    if 'pgs_overlap_unresolved' in overview and overview.pgs_overlap_unresolved.any():warnings.append('PGS discovery overlap unresolved. Estimates describe internal evaluation.')
    if len(design):warnings.append(f"{(design.outside<design.budget).sum()} assay runs have fewer strict complement markers than the marker budget.")
    if len(read('omics_status')):warnings.append('Inspect sparse and unavailable assay contrasts in the Coverage sheet.')
    lines=['# LE8 | YGB','',*warnings,'','## Incident disease · held-out AUC','']
    six=read('six_models');dc=read('six_contrasts')
    if len(six) and len(dc):
        scores=six.pivot(index='Y',columns='id',values='AUC')
        lines+=['M3 versus M6, holding covariates and PGS constant.']
        for r in dc.query("measure=='AUC' and id=='M6' and versus=='M3'").itertuples():
            lines.append(f"- {DISEASES.get(r.Y,r.Y)}  {scores.loc[r.Y,'M3']:.4f} → {scores.loc[r.Y,'M6']:.4f}, paired Δ {r.delta_AUC:+.4f} ({r.lower:+.4f} to {r.upper:+.4f}).")
    else:
        lines.append('Unadjusted comparison with mean + PGS.')
        for y,r in v.iterrows():
            lines.append(f"- {DISEASES.get(y,y)} ({int(r.n):,})  {r.equal_pgs_AUC:.4f} → {r.test_AUC:.4f}, paired Δ {r.delta_AUC:+.4f} ({r.delta_AUC_low:+.4f} to {r.delta_AUC_high:+.4f}).")
    if 'test_R2' in overview:
        lines+=['','## Continuous traits · held-out R²','']
        for r in overview.dropna(subset=['test_R2']).itertuples():
            if 'R2' in six:
                z=six[six.Y.eq(r.Y)].set_index('id')
                if {'M3','M6'}<=set(z.index):
                    lines.append(f"- {r.Y} (test n={int(z.loc['M6','N']):,}) M3 {z.loc['M3','R2']:.4f} → M6 {z.loc['M6','R2']:.4f}.")
                    continue
            lines.append(f"- {r.Y} (cohort n={int(r.n):,}) mean + PGS {r.equal_pgs_R2:.4f} → core {r.test_R2:.4f}.")
    lines+=['',*extensions]
    (out/'Results.md').write_text('\n'.join(lines)+'\n')
    (out/'index.html').write_text('<!doctype html><meta charset="utf-8"><title>LE8 | YGB</title><style>body{font:16px system-ui;color:#14384f;max-width:980px;margin:32px auto}img{width:98%}a{color:#087e73}td,th{padding:6px}</style><h1>LE8 and polygenic risk</h1>'+
        ''.join('<p>'+escape(t)+'</p>' for t in warnings)+'<p><a href="Tables.xlsx">Tables.xlsx</a></p>'+
        ('<p><a href="Explainers.xlsx">Explainers.xlsx</a></p>' if (out/'Explainers.xlsx').is_file() else '')+
        ''.join('<p>'+escape(t)+'</p>' for t in extensions if not t.startswith('##'))+
        overview[[c for c in ['Y','n','winner','equal_pgs_AUC','test_AUC','adjusted_AUC','test_R2'] if c in overview]].to_html(index=False,float_format=lambda a:f'{a:.4f}',na_rep='–',border=0)+
        ''.join(f'<h2>{k}</h2><a href="{k}.pdf">PDF</a> · <a href="{k}.svg">SVG</a><img src="{k}.svg">' for k in plates)+
        ''.join(f'<h2>{name}</h2><a href="{k}.pdf">PDF</a> · <a href="{k}.out.xlsx">Source data</a><img src="{k}.svg">' for k,name in art))
if __name__=='__main__':
    from pathlib import Path
    import sys
    create(Path(sys.argv[1]),Path(sys.argv[2]))
