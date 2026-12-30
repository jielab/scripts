"""Education paper plates from the current analysis. No synthetic observations or anatomy."""
import textwrap
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import colors
from matplotlib.collections import PolyCollection
from matplotlib.lines import Line2D
from scipy.stats import spearmanr
from sources import HERE,FOODS

BLUE='#116b83'; RUST='#b34e32'; INK='#263840'; GREY='#869599'; LIGHT='#d9e0e1'
COL=[BLUE,RUST]; NAMES=dict(zip(FOODS,['Coffee','Tea']))
CM=colors.LinearSegmentedColormap.from_list('signed',['#1a668b','#9dc5d5','#f6f4ee','#edb396','#ae3d2d'])
STYLE={'font.family':'DejaVu Sans','font.size':9.4,'axes.titlesize':11,'axes.labelsize':9.5,
       'axes.spines.right':False,'axes.spines.top':False,'axes.edgecolor':'#899496',
       'axes.labelcolor':INK,'text.color':INK,'xtick.color':INK,'ytick.color':INK,
       'ytick.labelsize':8.8,'xtick.labelsize':8.8,'pdf.fonttype':42}
LEGENDS={
'1':('Sweetness within a drink and the educational gradient','a, LDSC estimates across food categories on the released rating scale. Open dots identify within-outcome q ≥ 0.05. Bars mark category medians. b, Individual ratings and the two unsweetened-minus-sweetened contrasts. c, Degree coefficients with demographic adjustment and after adding income and deprivation in the same sample. Bars in b and c show 95% intervals. d, Spearman correlations of the two contrasts with all available food-group intakes. Correlations are unadjusted.'),
'2':('Education components and liking for effortful activities','a, Component-specific LDSC estimates across matched food traits. Only the two difference scores are recoded to favour the unsweetened preparation. The diagonal denotes equal correlation. b, Cog and NonCog components for the six beverage measures. c, Within-drink differences estimated using LDSC and HDL, with conservative 95% intervals allowing for unknown sampling covariance. d, Education- and activity-adjusted associations with three nine-point ratings of effortful activities. Coefficients are rating points per point of relative preference. All error bars represent 95% intervals.'),
'3':('Direction, sensitivity and overlap in the instrument analyses','a, Estimators using education instruments. b, Reverse direction using the available coffee and tea instruments. c, Education-to-preference IVW using main-release instruments and instruments selected in the earlier UK Biobank-independent EA2 discovery analysis. d, Uncorrected and sample-overlap-corrected MRlap coefficients on its standardized scale, in both directions. All estimates are oriented to greater relative liking for the unsweetened preparation. Intervals are 95%.'),
'4':('Genome-wide sharing and resolution at individual loci','a, PLACO+ reference-defined lead variants across autosomes. Positions use GRCh38 and alternating shading distinguishes chromosomes. The dashed line marks P = 5 × 10⁻⁸. The plotted leads are a subset of each complete scan. b, Regional probability of sharing for all estimable windows, in descending order within each drink. c, Shared leads with P(H4) ≥ 0.8 in both drinks, with their conditional SNP probabilities and 95% credible-set sizes at the primary prior. d, H3 and H4 posterior probabilities at the rs1620977 region across shared priors. H3 indicates distinct causal variants, H4 a shared causal variant under the single-signal model.'),
'5':('Cortical anatomy and concordance across brain measurements','a, Desikan–Killiany cortical thickness estimates mapped to fsaverage5. Left and right lateral and medial surfaces use the same signed coefficient scale. Colour denotes q < 0.05 among all imaging fields tested per drink. Grey includes unmeasured and subthreshold parcels. b, All MRI fields measured for both drinks, coloured by family. c, Significant fields for coffee only, for both drinks and for tea only under the same within-drink criterion. d, Fields passing that criterion in both drinks, ranked by the smaller absolute standardized effect. Up to six are displayed with 95% intervals.'),
'S7':('Tissue expression and gene mapping','a, Standardized MAGMA tissue coefficients. b, GTEx v8 effects at rs1620977 for A relative to G in the available source files. c, Minimum nominal cis-eQTL P for NEGR1 within each supplied SingleBrain cell type. d, Genes with mapping evidence.'),
'S8':('Regional association profiles at the chromosome 1 locus','Each column uses an education–drink follow-up window. Points display measured single-variant P values on GRCh38 for each available behavioural or expression track. The line marks rs1620977. Only tracks with source rows in the interval are displayed.'),
'S9':('Joint education and preference profiles across measured modalities','Counts use estimable fields for each modality and model term. Rows distinguish the degree/unsweetened versus nondegree/sweetened group comparison from the education-by-preference interaction. Counts use the adjusted q values in the fitted output.'),
}
def panel(ax,letter,title):
    ax.set_title(letter+'   '+title,loc='left',fontweight='bold',pad=9)
def zero(ax):
    ax.axvline(0,color='#9ba6a8',lw=.8,zorder=0);ax.grid(axis='x',lw=.45,alpha=.24)
def points(ax,y,x,se,color,marker='o',label=None):
    ax.errorbar(x,y,xerr=1.96*np.asarray(se),fmt=marker,color=color,label=label,
                markersize=4,elinewidth=1.1,capsize=1.8,zorder=3)
def legend(ax,ncol=2,**kwargs):
    ax.legend(frameon=False,fontsize=8,ncol=ncol,handlelength=1.4,columnspacing=.9,**kwargs)
def rowlabels(ax,labs):
    ax.set_yticks(np.arange(len(labs)),labs);ax.set_ylim(len(labs)-.45,-.55);zero(ax)
def paired(ax,frame,keys,by,value,se,labels,groups=('G738','G855'),groupnames=('Coffee','Tea'),drawlegend=True):
    rowlabels(ax,labels)
    for i,(group,name) in enumerate(zip(groups,groupnames)):
        z=frame[frame[by]==group].set_index('row').reindex(keys)
        points(ax,np.arange(len(keys))+(i-.5)*.31,z[value],z[se],COL[i],label=name)
    if drawlegend:legend(ax,loc='best')
def grid(size,rows,cols,**kw):
    fig=plt.figure(figsize=size,layout='constrained')
    fig.get_layout_engine().set(w_pad=.055,h_pad=.065,hspace=.085,wspace=.11)
    return fig,fig.add_gridspec(rows,cols,**kw)
def block(fig,spec):
    return fig.add_subplot(spec)
def hmap(ax,frame,limit,labels=None):
    im=ax.imshow(frame.to_numpy(float),aspect='auto',vmin=-limit,vmax=limit,cmap=CM,interpolation='nearest')
    ax.set_yticks(range(len(frame)),labels if labels else frame.index)
    ax.set_xticks(range(len(frame.columns)),frame.columns)
    for i in range(len(frame)):
        for j,v in enumerate(frame.iloc[i]):
            if pd.notna(v):ax.text(j,i,f'{v:+.2f}',ha='center',va='center',fontsize=8.5,color='white' if abs(v)>.75*limit else INK)
    ax.tick_params(length=0);return im

def figure1(t):
    fig,g=grid((8.8,8),3,2,height_ratios=[1.05,.9,1.15])
    a=block(fig,g[:2,0]);x=t['screen'].dropna(subset=['rg']).copy()
    cats=x.groupby('category').rg.median().sort_values().index
    for i,cat in enumerate(cats):
        z=x[x.category==cat].sort_values('food');jitter=np.random.default_rng(i).uniform(-.22,.22,len(z));sig=z.rg_q<.05
        a.scatter(z.rg,i+jitter,facecolors=[BLUE if v else 'white' for v in sig],edgecolors=BLUE,s=15,linewidths=.65,alpha=.82)
        a.plot([z.rg.median()]*2,[i-.25,i+.25],color=INK,lw=1.8)
    labs={'Total Animal Products':'Animal products','Flavor/Taste preference':'Flavour / taste','Vegetable/Beans':'Vegetables / beans','Alcohol/Beverage':'Alcohol / beverages','Coffee/Tea':'Coffee / tea','Dairy/Cheese':'Dairy / cheese','Processed products':'Processed foods'}
    a.set_yticks(range(len(cats)),[labs.get(c,c) for c in cats]);zero(a);a.set_xlabel('Genetic correlation with education');panel(a,'a','Food-liking screen')
    a=block(fig,g[0,1]);d=t['items'];ids=['Without sugar','With sugar','Difference'];rowlabels(a,ids)
    for i,idx in enumerate(([0,1,4],[2,3,5])):
        z=d.iloc[idx];points(a,np.arange(3)+(i-.5)*.31,z.estimate,z.rg_se,COL[i],label=['Coffee','Tea'][i])
    legend(a,loc='lower right');a.set_xlabel('Genetic correlation');panel(a,'b','Drink preparation')
    a=block(fig,g[1,1]);z=t['observed'].assign(row=lambda d:d.model)
    paired(a,z,['demographic','socioeconomic'],'food','estimate','se',['Demographic','+ Income and\ndeprivation'],drawlegend=False)
    a.set_xlabel('Difference by degree status (SD)');panel(a,'c','University or college degree')
    z=t['intake'].pivot(index='intake_field',columns='pair_food',values='rho_unsweet').sort_values('G738')
    z.columns=['Coffee','Tea'];bottom=g[2,:].subgridspec(1,2,wspace=.46)
    for k,part in enumerate(np.array_split(np.arange(len(z)),2)):
        a=block(fig,bottom[0,k]);dp=z.iloc[part];hmap(a,dp,.16)
        a.set_yticklabels([s.replace('Savoury Foods and Condiments','Savoury foods / condiments').replace('Non-alcoholic Beverages','Non-alcoholic drinks') for s in dp.index])
        if k==0:panel(a,'d','Reported food-group intake')
    return fig

def figure2(t):
    fig,g=grid((8.8,7.6),2,2,height_ratios=[1.14,1])
    if "component_screen" in t:
        a=block(fig,g[0,0]);x=t['component_screen'].query('method=="ldsc"').dropna(subset=['Cog','NonCog'])
        a.scatter(x.Cog,x.NonCog,s=13,color='#a6b7bc',edgecolors='none');a.axline((0,0),slope=1,color=GREY,ls='--',lw=.9);a.axhline(0,color=LIGHT,lw=.8);a.axvline(0,color=LIGHT,lw=.8)
        for i,f in enumerate(FOODS):
            if not x.trait1.eq(f).any():continue
            r=x[x.trait1==f].iloc[0];a.scatter(r.Cog,r.NonCog,s=51,facecolor=COL[i],edgecolors='white',linewidth=.8,zorder=4,label=NAMES[f])
        legend(a);a.set(xlabel='Genetic correlation with Cog',ylabel='Genetic correlation with NonCog');panel(a,'a','Food traits across education components')
        a=block(fig,g[0,1]);z=x.set_index('trait1').reindex(t['items'].food).loc[:,['Cog','NonCog']];hmap(a,z,.48,['Coffee, no sugar','Coffee, with sugar','Tea, no sugar','Tea, with sugar','Coffee contrast','Tea contrast']);panel(a,'b','Within-drink comparisons')
        a=block(fig,g[1,0]);z=t['components'].assign(row=lambda x:x.method)
        methods=list(dict.fromkeys(z.method))
        paired(a,z,methods,'trait1','delta','max_se',[m.upper() for m in methods])
        a.set_xlabel('Difference in correlation (NonCog − Cog)');panel(a,'c','Component difference')
    else:
        a=block(fig,g[0,:]);d=t["items"];rowlabels(a,list(d.label))
        points(a,np.arange(len(d)),d.estimate,d.rg_se,BLUE)
        a.set_xlabel("Genetic correlation with educational attainment")
        panel(a,"a","Beverage ratings and contrasts")
        a=block(fig,g[1,0]);z=t["profiles"].assign(row=lambda d:d.trait)
        paired(a,z,["fluid_intelligence.z","reaction_time.z","pairs_matching.z"],"pair_food","beta_unsweet","se",
               ["Fluid intelligence","Reaction time","Pairs matching"])
        panel(a,"b","Cognitive measures")
        a.set_xlabel("Test score per preference point")
    a=block(fig,g[1,1]);z=t['profiles'].assign(row=lambda d:d.trait)
    paired(a,z,['liking_stairs','liking_sweat','liking_gym'],'pair_food','beta_unsweet','se',['Taking the stairs','Working up a sweat','Going to the gym'],drawlegend=False)
    a.set_xlabel('Activity rating per preference point');panel(a,'d' if 'component_screen' in t else 'c','Liking for physical effort')
    return fig

def figure3(t):
    fig,g=grid((8.8,7.3),2,2)
    z=t['methods'].assign(row=lambda d:d.method);m=['Inverse variance weighted','BWMR','MR Egger','Weighted median','Weighted mode'];labs=['IVW','BWMR','MR-Egger','Weighted median','Weighted mode']
    a=block(fig,g[0,0]);paired(a,z[z.exposure=='edu'],m,'food','estimate','se',labs);a.set_xlabel('Preference per unit of education');panel(a,'a','Education to relative preference')
    a=block(fig,g[0,1]);paired(a,z[z.outcome=='edu'],m+['Wald ratio'],'food','estimate','se',labs+['Wald ratio'],drawlegend=False);a.set_xlabel('Education per preference unit');panel(a,'b','Preference to education')
    a=block(fig,g[1,0]);d=t['ivw'].assign(row=lambda x:x.release)
    paired(a,d,['EA4','EA2'],'drink','estimate','se',['EA4','EA2'],groups=('Coffee','Tea'),drawlegend=False)
    a.set_xlabel('IVW coefficient (release-specific scales)');panel(a,'c','Independent instrument discovery')
    a=block(fig,g[1,1]);z=t['overlap'].copy();keys=[('reverse','observed'),('reverse','corrected'),('forward','observed'),('forward','corrected')];rowlabels(a,['EA → drink, raw','EA → drink, corrected','Drink → EA, raw','Drink → EA, corrected'])
    for i,f in enumerate(FOODS):
        v=z[z.pair_food==f].set_index('direction')
        for j,(dr,typ) in enumerate(keys):
            points(a,j+(i-.5)*.31,-v.loc[dr,typ+'_effect'],v.loc[dr,typ+'_effect_se'],COL[i])
    a.set_xlabel('Standardized MRlap coefficient');panel(a,'d','Sample overlap')
    return fig

# GRCh38 autosomal chromosome lengths, bp (primary assembly).
LENGTH=np.array([248956422,242193529,198295559,190214555,181538259,170805979,159345973,145138636,138394717,133797422,135086622,133275309,114364328,107043718,101991189,90338345,83257441,80373285,58617616,64444167,46709983,50818468])
def figure4(t):
    fig,g=grid((8.8,8.3),3,2,height_ratios=[1.25,1,1])
    top=g[0,:].subgridspec(2,1,hspace=.04);starts=np.r_[0,LENGTH.cumsum()[:-1]]/1e6;ends=LENGTH.cumsum()/1e6
    alpha=t['leads'].p.min()
    if 'genome_bins' in t:alpha=min(alpha,t['genome_bins'].p.min())
    ylim=max(10,-np.log10(alpha)+.8)
    for i,f in enumerate(FOODS):
        a=block(fig,top[i,0]);z=t['leads'].query('pair_food==@f').dropna(subset=['pos38','p']).copy()
        for j in range(0,22,2):a.axvspan(starts[j],ends[j],color='#edeff0',lw=0,zorder=0)
        if 'genome_bins' in t:
            bg=t['genome_bins'].query('pair_food==@f')
            a.scatter(starts[bg.chr.astype(int)-1]+bg.pos38/1e6,-np.log10(bg.p),s=2,color='#a1b0b4',linewidths=0,rasterized=True)
        x=starts[z.chr.astype(int)-1]+z.pos38/1e6
        a.scatter(x,-np.log10(z.p),s=12,color=COL[i],linewidth=0,zorder=2);a.axhline(-np.log10(5e-8),lw=.7,ls='--',color=GREY)
        a.set(xlim=(0,ends[-1]),ylim=(0 if 'genome_bins' in t else 4.6,ylim),ylabel=NAMES[f]);a.tick_params(length=2)
        a.set_xticks((starts+ends)/2,[str(k) if i else '' for k in range(1,23)],fontsize=8)
        if i==0:panel(a,'a','PLACO+ lead variants across the genome (−log₁₀ P)')
        else:a.set_xlabel('Chromosome')
    a=block(fig,g[1,0]);z=t['regions_primary']
    for i,f in enumerate(FOODS):
        v=z[z.pair_food==f].sort_values('PP_H4',ascending=False)
        a.plot(np.arange(1,len(v)+1),v.PP_H4,'o-',ms=2.5,color=COL[i],label=NAMES[f],lw=.9)
    a.axhline(.8,ls='--',color=GREY,lw=.8);a.set(xlabel='Ranked GWAS window',ylabel='P(H4)',ylim=(-.03,1.05));legend(a);panel(a,'b','All regional colocalizations')
    a=block(fig,g[1,1]);high=z[z.PP_H4.ge(.8)]
    common=high.groupby('shared_lead').pair_food.nunique();common=common[common==2].index
    h=high[high.shared_lead.isin(common)].sort_values(['chr','pair_food'])
    a.set_axis_off();panel(a,'c','Shared lead in both drinks')
    if len(h):
        body=[[r.shared_lead,NAMES[r.pair_food],f'{r.PP_SNP_given_H4:.5f}',str(int(r.credible_set_size))] for r in h.itertuples()]
        tab=a.table(cellText=body,colLabels=['Variant','Drink','SNP PP¹','CS²'],cellLoc='left',colLoc='left',bbox=[0,.24,1,.69],colWidths=[.34,.23,.25,.18]);tab.auto_set_font_size(False);tab.set_fontsize(8.4)
        for (row,col),cell in tab.get_celld().items():
            cell.set_edgecolor('white');cell.set_facecolor('#e1eaed' if row==0 else ('#f1f4f4' if row%2 else 'white'))
        a.text(0,.11,'¹ Conditional on H4.  ² Variants in the 95% set.',transform=a.transAxes,fontsize=8.2)
    else:a.text(0,.6,'No common lead at the specified threshold.')
    a=block(fig,g[2,:]);v=t['coloc'].sort_values(['pair_food','p12']);ticks=np.arange(len(v))
    if v.empty:a.text(.5,.5,"No estimable window spanning rs1620977",ha="center",transform=a.transAxes)
    a.bar(ticks,v.PP_H4,color=[COL[FOODS.index(f)] for f in v.pair_food],width=.64,label='Shared (H4)')
    a.bar(ticks,v.PP_H3,bottom=v.PP_H4,color='#b6c3c6',width=.64,label='Distinct (H3)')
    a.bar(ticks,1-v.PP_H4-v.PP_H3,bottom=v.PP_H4+v.PP_H3,color='#edf0f0',width=.64)
    for j,r in enumerate(v.itertuples()):a.text(j,r.PP_H4/2,f'{r.PP_H4:.3f}',ha='center',va='center',color='white',fontsize=8.8)
    a.set_xticks(ticks,[NAMES[r.pair_food]+'\n'+f'{r.p12:.0e}' for r in v.itertuples()]);a.set(ylabel='Posterior probability',ylim=(0,1.02));panel(a,'d','rs1620977 window across shared priors')
    a.text(.99,1.07,'Colour = H4     Grey = H3     Pale = H0–H2',fontsize=8.4,transform=a.transAxes,ha='right')
    return fig

FAM={'ThicknessDK':'Cortical thickness','FA27':'Fractional anisotropy','MD27':'Mean diffusivity','Volume139':'Regional volume','WMH':'White-matter lesions'}
FAMC=dict(zip(FAM,['#167384','#98618c','#66814b','#c2794d','#56546e']))
DK='bankssts caudalanteriorcingulate caudalmiddlefrontal cuneus entorhinal fusiform inferiorparietal inferiortemporal isthmuscingulate lateraloccipital lateralorbitofrontal lingual medialorbitofrontal middletemporal parahippocampal paracentral parsopercularis parsorbitalis parstriangularis pericalcarine postcentral posteriorcingulate precentral precuneus rostralanteriorcingulate rostralmiddlefrontal superiorfrontal superiorparietal superiortemporal supramarginal frontalpole temporalpole transversetemporal insula'.split()
def atlas_view(ax,mesh,hemi,side,values,norm):
    tri=mesh[hemi+'_faces'];xyz=mesh[hemi+'_vertices'][tri];lab=mesh[hemi+'_parcel'][tri[:,0]]
    normals=np.cross(xyz[:,1]-xyz[:,0],xyz[:,2]-xyz[:,0])
    normals/=np.maximum(np.linalg.norm(normals,axis=1)[:,None],1e-10)
    light=.65+.35*np.abs(normals@np.array([.8*side,-.3,.52]))
    val=np.where(lab>=0,values[lab],np.nan);rgb=CM(norm(val))[:,:3];rgb[~np.isfinite(val)]=.88
    order=np.argsort(side*xyz[:,:,0].mean(axis=1));xy=np.stack((side*xyz[:,:,1],xyz[:,:,2]),axis=-1)
    ax.add_collection(PolyCollection(xy[order],facecolors=(rgb*light[:,None])[order],edgecolors='face',linewidths=.10,rasterized=True))
    ax.autoscale_view();ax.set_aspect('equal');ax.set_axis_off()
def region_name(x):
    s=str(x).replace('Volume of grey matter in ','').replace('Volume of ','').replace(' (left)',' (L)').replace(' (right)',' (R)')
    if ' generated by' in s:
        s=s.split(' generated by')[0].replace('Mean thickness of ','').replace(' in the left hemisphere',' (L)').replace(' in the right hemisphere',' (R)')
    if 'right medial lemniscus' in s.lower():return 'Medial lemniscus FA (R)'
    return s.replace('Parahippocampal Gyrus, anterior division','Anterior parahippocampal').replace('posterior division','posterior').replace('anterior division','anterior')
def figure5(t):
    fig,g=grid((8.8,8.7),3,2,height_ratios=[1.3,1.03,1.04])
    # Each of the four columns is a distinct viewing direction.
    top=g[0,:].subgridspec(3,5,height_ratios=[.14,1,1],width_ratios=[.29,1,1,1,1],wspace=.015,hspace=.015)
    h=block(fig,top[0,:]);h.axis('off');h.text(0,.45,'a   Cortical thickness',fontweight='bold',fontsize=11)
    z=t['mri'].query('family=="ThicknessDK"');lim=max(abs(z.benefit).max(),.001);norm=colors.Normalize(-lim,lim)
    h.text(.56,.45,f'β range ±{lim:.3f} SD/SD; blue = lower, red = higher',fontsize=8.7)
    with np.load(HERE.parent/'config/cortical-atlas.npz') as mesh:
        for i,f in enumerate(FOODS):
            label=block(fig,top[i+1,0]);label.axis('off');label.text(.4,.5,NAMES[f],ha='center',va='center',rotation=90,fontweight='bold',color=COL[i])
            v=z[z.pair_food==f].set_index('atlas_key');keys=[k+'_'+r for k in ('lh','rh') for r in DK]
            co=v.benefit.where(v.FDR_exposure_all.lt(.05)).reindex(keys).to_numpy()
            for j,(hem,side,name) in enumerate([('lh',-1,'Left lateral'),('lh',1,'Left medial'),('rh',1,'Right lateral'),('rh',-1,'Right medial')]):
                a=block(fig,top[i+1,j+1]);atlas_view(a,mesh,hem,side,co,norm)
                if i==0:a.set_title(name,fontsize=8.9,pad=.7)
    a=block(fig,g[1,0]);m=t['paired_mri']
    for fam,v in m.groupby('family'):
        a.scatter(v.benefit_coffee,v.benefit_tea,s=14,alpha=.8,color=FAMC.get(fam,GREY),label=FAM.get(fam,fam),linewidth=0)
    a.axhline(0,c=GREY,lw=.6);a.axvline(0,c=GREY,lw=.6);a.set(xlabel='Coffee coefficient (SD/SD)',ylabel='Tea coefficient (SD/SD)')
    a.legend(handles=[Line2D([],[],marker='o',ls='',color=FAMC[f],label=l,ms=3) for f,l in zip(FAM,['DK','FA','MD','Vol.','WMH'])],fontsize=7,frameon=False,loc='lower right',ncol=2,columnspacing=.2,handletextpad=.12,borderpad=.05)
    a.text(.04,.93,f'Spearman ρ = {m.benefit_coffee.corr(m.benefit_tea,method="spearman"):.2f}',transform=a.transAxes,fontsize=8.5)
    panel(a,'b','All matched MRI fields')
    a=block(fig,g[1,1]);co=m.FDR_exposure_all_coffee.lt(.05);te=m.FDR_exposure_all_tea.lt(.05)
    for j,(mask,lab,c) in enumerate([(co&~te,'Coffee only',BLUE),(co&te,'Both','#364952'),(~co&te,'Tea only',RUST)]):
        a.barh(np.arange(len(FAM))+(j-1)*.22,[int((mask & m.family.eq(fam)).sum()) for fam in FAM],height=.21,color=c,label=lab)
    a.set_yticks(range(len(FAM)),['Thickness','FA','MD','Volume','WMH']);a.invert_yaxis();a.set_xlabel('Fields passing FDR');legend(a,3,loc='lower right');panel(a,'c','Overlap by MRI family')
    a=block(fig,g[2,:]);v=m[m.both_q05].copy();v['minabs']=v[['benefit_coffee','benefit_tea']].abs().min(axis=1);v=v.nlargest(6,'minabs')
    if len(v):
        z=t['mri'].copy();z['row']=z.field_id
        paired(a,z,v.field_id.tolist(),'pair_food','benefit','SE_standardized',[textwrap.fill(region_name(s),34) for s in v.label]);a.set_xlabel('MRI SD per SD of relative preference')
    else:a.text(.2,.5,'No MRI fields passed both thresholds.',transform=a.transAxes)
    panel(a,'d','Leading associations present for both drinks')
    return fig

def molecular(t):
    fig,g=grid((8.8,7.2),2,2)
    a=block(fig,g[0,0]);z=t['tissues'].pivot(index='VARIABLE',columns='pair_food',values='BETA_STD');brain=z.index.str.startswith('Brain_')
    for mask,lab,c in [(~brain,'Other tissues',GREY),(brain,'Brain regions',BLUE)]:
        a.scatter(z.loc[mask,'G738'],z.loc[mask,'G855'],s=23,c=c,label=lab)
    a.axline((0,0),slope=1,c=LIGHT,ls='--');legend(a);a.set(xlabel='Coffee MAGMA standardized β',ylabel='Tea MAGMA standardized β');panel(a,'a','Expression enrichment across tissues')
    a=block(fig,g[0,1]);z=t['gtex']
    if z.empty:a.text(.5,.5,"No matching GTEx pair in the supplied files",ha="center",transform=a.transAxes)
    else:
        lab=[r.tissue.replace("_"," ")+"/"+r.gene for r in z.itertuples()]
        rowlabels(a,lab);a.scatter(z.NES_A_vs_G,range(len(z)),s=33,c=BLUE)
        a.tick_params(axis="y",labelsize=7)
        a.set_xlabel("Normalized effect, A versus G")
    panel(a,"b","rs1620977 expression")
    a=block(fig,g[1,0]);z=t["singlebrain"]
    if z.empty:a.text(.5,.5,"SingleBrain nominal data unavailable",ha="center",transform=a.transAxes)
    else:
        a.barh(np.arange(len(z)),-np.log10(z.p),color=[BLUE,RUST][:len(z)],height=.45)
        a.invert_yaxis();a.set_yticks(range(len(z)),[r.cell+"\n"+r.lead for r in z.itertuples()])
        a.set_xlabel("−log₁₀(minimum nominal P)")
    panel(a,"c","Glial cis-eQTLs for NEGR1")
    a=block(fig,g[1,1]);z=t['gene_evidence'];kk=['Position','MAGMA','eQTLGen','GTEx_Whole_Blood','SMR_Whole_Blood','SMR_eQTLGen'];labs=['Position','MAGMA','eQTLGen','GTEx blood','SMR, GTEx','SMR, eQTLGen']
    for i,f in enumerate(FOODS):
        y=z[z.pair_food==f][kk].sum();a.barh(np.arange(len(kk))+(i-.5)*.32,y,height=.30,color=COL[i],label=NAMES[f])
    a.set_yticks(np.arange(len(kk)),labs);a.invert_yaxis();a.set_xlabel('Genes with mapping evidence');legend(a,loc='lower right');panel(a,'d','Gene-mapping evidence')
    return fig
def supplemental_tracks(t):
    tracks=t['regional_tracks'];labels=tracks.track.drop_duplicates().tolist()
    fig,axs=plt.subplots(len(labels),2,figsize=(8.8,max(3,1.65*len(labels))),squeeze=False,layout='constrained')
    for i,tr in enumerate(labels):
        for j,food in enumerate(FOODS):
            a=axs[i,j];z=tracks[(tracks.track==tr)&(tracks.pair_food==food)]
            a.scatter(z.POS/1e6,-np.log10(z.P.clip(lower=1e-300)),s=5,color=COL[j],rasterized=True)
            a.axvline(72.263459,lw=.8,ls='--',color=INK)
            if i==0:a.set_title(NAMES[food]+' window')
            if i==len(labels)-1:a.set_xlabel('Chr 1 position (Mb, GRCh38)')
            if j==0:a.set_ylabel(tr+'\n−log₁₀ P')
    return fig
def supplemental_groups(t):
    z=t['fill_counts'].query('term in ["degree_unsweet_vs_nondegree_sweet","interaction"]')
    fig,axs=plt.subplots(2,2,figsize=(8.8,5),layout='constrained')
    for ax,(key,v) in zip(axs.flat,z.groupby(['drink','term'],sort=True)):
        pct=100*v.q05/v.estimable.replace(0,np.nan);ax.barh(v.layer,pct,color=BLUE if key[0]=='coffee' else RUST)
        for j,r in enumerate(v.itertuples()):ax.text(.98,j,f'{r.q05}/{r.estimable}',ha='right',transform=ax.get_yaxis_transform(),fontsize=8)
        ax.set_xlim(0,110);ax.set_xlabel('FDR-significant fields (%)');ax.set_title(key[0].title()+' · '+('group difference' if key[1]!='interaction' else 'interaction'))
    return fig
RENDER={'1':figure1,'2':figure2,'3':figure3,'4':figure4,'5':figure5,'S7':molecular,'S8':supplemental_tracks,'S9':supplemental_groups}
def render(k,t,out):
    with plt.rc_context(STYLE):
        fig=RENDER[k](t)
        for fmt in ['pdf','png']:fig.savefig(out/f'Figure{k}.{fmt}',dpi=300,facecolor='white')
        plt.close(fig)

def subgroup_sensitivity(t):
    fig,g=grid((8.5,5.5),2,2,height_ratios=[1,.8]);a=block(fig,g[0,0]);p=t['observed'].assign(row=lambda x:x.model)
    paired(a,p,['demographic','socioeconomic'],'food','estimate','se',['Demographic','+ Income and\ndeprivation'])
    panel(a,'a','Degree and beverage preference');a.set_xlabel('Difference in standardized preference')
    a=block(fig,g[0,1]);p=t['profiles'].assign(row=lambda x:x.trait)
    paired(a,p,['fluid_intelligence.z','numeric_memory.z','pairs_matching.z','reaction_time.z'],'pair_food','beta_unsweet','se',['Fluid intelligence','Numeric memory','Pairs matching','Reaction time'],drawlegend=False)
    panel(a,'b','Cognitive tests');a.set_xlabel('Test SD per preference point')
    for j,(tr,title,unit) in enumerate([('summed_mvpa','Weekly moderate-to-vigorous activity','Minutes/week per preference point'),('pa_met_tot','Total physical activity','Total activity score per preference point')]):
        a=block(fig,g[1,j]);d=p[p.trait.eq(tr)].set_index('pair_food').loc[list(FOODS)];rowlabels(a,['Coffee','Tea'])
        for i,(_,r) in enumerate(d.iterrows()):points(a,i,r.beta_unsweet,r.se,COL[i])
        panel(a,'cd'[j],title);a.set_xlabel(unit)
    return fig

def tracts(t):
    fig,g=grid((8.6,6.5),2,1,height_ratios=[1,1]);d=t['mri'];ids=d[d.family.eq('FA27')].drop_duplicates('atlas_key').atlas_key.tolist()
    for i,fam in enumerate(['FA27','MD27']):
        zz=d[d.family.eq(fam)];a=block(fig,g[i,0])
        z=zz.pivot(index='pair_food',columns='atlas_key',values='benefit').reindex(index=FOODS,columns=ids)
        q=zz.pivot(index='pair_food',columns='atlas_key',values='FDR_exposure_all').reindex(index=FOODS,columns=ids)
        rng=d[d.family.isin(['FA27','MD27'])].benefit.abs().max();im=a.imshow(z,vmin=-rng,vmax=rng,aspect='auto',cmap=CM)
        for row,col in np.argwhere(q.to_numpy()<.05):a.scatter(col,row,s=12,c='black',edgecolors='white',linewidths=.4)
        a.set_xticks(np.arange(len(ids)),[x.upper().replace('_','-') for x in ids],rotation=65,ha='right')
        a.set_yticks([0,1],['Coffee','Tea']);a.tick_params(length=0)
        fig.colorbar(im,ax=a,shrink=.76,pad=.025,label='Standardized β')
        panel(a,'ab'[i],FAM[fam]+' in 27 white-matter tracts')
    return fig
def blood_evidence(t):
    fig,g=grid((8.7,7.6),2,2,height_ratios=[1,1.15])
    for i,food in enumerate(FOODS):
        ax=block(fig,g[0,i]);z=t['smr'][t['smr'].pair_food.eq(food)].copy()
        z=z[z.Tissue.isin(['eQTLGen','Whole_Blood'])]
        # Clipping adjusted P values at one creates ties at zero.
        for tissue,marker in [('eQTLGen','o'),('Whole_Blood','^')]:
            v=z[z.Tissue.eq(tissue)]
            x=-np.log10(v['p_Bonferroni_'+food].clip(lower=1e-300));y=-np.log10(v.p_Bonferroni_edu.clip(lower=1e-300))
            ax.scatter(x,y,s=13,alpha=.57,marker=marker,c=BLUE if marker=='o' else RUST,label=tissue.replace('_',' '))
            for ix in v.index[(v['p_Bonferroni_'+food]<.05)&(v.p_Bonferroni_edu<.05)]:
                ax.annotate(v.loc[ix,'Gene'],(x.loc[ix],y.loc[ix]),xytext=(4,2),textcoords='offset points',fontsize=8)
        ax.axhline(-np.log10(.05),c=GREY,ls='--',lw=.8);ax.axvline(-np.log10(.05),c=GREY,ls='--',lw=.8)
        legend(ax,loc='upper right');ax.set(xlabel='Drink −log₁₀(adjusted P)',ylabel='Education −log₁₀(adjusted P)');panel(ax,'ab'[i],NAMES[food]+' and education')
    ax=block(fig,g[1,0]);v=t['expr_coloc'].query('tissue=="eQTLGen" & status=="ok"').copy()
    v=v.sort_values(['pair_food','comparison']);yy=np.arange(len(v));ax.barh(yy,v.PP_H4,color=BLUE,label='H4');ax.barh(yy,v.PP_H3,left=v.PP_H4,color=GREY,label='H3')
    ax.set_yticks(yy,[NAMES[r.pair_food]+' window\n'+('education' if r.comparison.startswith('edu') else 'drink') for r in v.itertuples()])
    ax.set_xlim(0,1);ax.set_xlabel('Posterior probability');legend(ax,loc='upper left');panel(ax,'c','Blood NEGR1 expression')
    ax=block(fig,g[1,1]);z=t['gene_evidence'];kk=['Position','MAGMA','eQTLGen','GTEx_Whole_Blood','SMR_Whole_Blood','SMR_eQTLGen']
    agg=z.groupby(['Gene','pair_food']).Evidence_count.max().unstack(fill_value=0).min(axis=1).sort_values(ascending=False,kind='stable')
    names=list(dict.fromkeys(['NEGR1','FAM76B']+agg.index.tolist()))[:7];mat=[]
    for gene in names:
        row=[]
        for field in kk:
            labs=z.loc[z.Gene.eq(gene)&z[field].eq(1),'pair_food'].unique()
            row.append(int(FOODS[0] in labs)+2*int(FOODS[1] in labs))
        mat.append(row)
    cm=colors.ListedColormap(['#f1f2f0',BLUE,RUST,'#454564'])
    ax.imshow(mat,cmap=cm,vmin=-.5,vmax=3.5,aspect='auto');ax.set_yticks(range(len(names)),names)
    ax.set_xticks(range(6),['Position','MAGMA','eQTLGen','GTEx blood','SMR, GTEx','SMR, eQTLGen'],rotation=48,ha='right')
    ax.set_xlabel('Blue: coffee    Rust: tea    Violet: both',fontsize=8);ax.tick_params(length=0);panel(ax,'d','Mapped-gene support')
    return fig
LEGENDS.update({
'S3':('Education adjustment, cognitive tests and reported physical activity','a, Estimates for degree holders versus others before and after socioeconomic adjustment. b, Standardized cognitive test score per point of unsweetened preference. c,d, Associations with weekly minutes of moderate-to-vigorous activity and total activity. Panels b–d show the estimates for the matching UK Biobank measurements and retain their native outcome units. Bars show 95% intervals.'),
'S5':('White-matter microstructure for the two drink preferences','Tract labels follow the UK Biobank AutoPtx diffusion-MRI convention. L and R denote hemispheres. a, Fractional anisotropy. b, Mean diffusivity. Both panels show MRI SD per SD of relative unsweetened preference. Dots mark q < 0.05 across all MRI measures within the drink. The source table gives full tract names.'),
'S6':('Matched blood probes, expression colocalization and gene mapping','a,b, Within-panel Bonferroni-adjusted SMR P values for nominally matched probes that passed both HEIDI filters. Thresholds at 0.05 are marked. Adjusted P values capped at one coincide at zero on the log scale. c, H3 and H4 for eQTLGen NEGR1 at primary priors. d, Two focal genes and five other mapped genes ranked by the smaller of the two beverage-specific evidence counts. Grey marks no recorded support. Mapping counts include nominal blood SMR.'),
})
RENDER.update({'S3':subgroup_sensitivity,'S5':tracts,'S6':blood_evidence})
