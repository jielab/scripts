"""Assemble native Word text and tables and the matching indexed data workbook."""
import copy,json,re
from pathlib import Path
import pandas as pd
import numpy as np
from docx import Document
from docx.shared import Inches,Pt,RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from lxml import etree as ET
from sources import HERE,FOODS
from results import DRINK
from figures import LEGENDS,figure_keys
TITLE='Shared genetic influences on educational attainment and preference for unsweetened coffee and tea'
PROSE=json.loads((HERE/'data/prose.json').read_text())
def doc():
    d=Document();s=d.sections[0]
    for k,v in dict(page_width=8.27,page_height=11.69,left_margin=.84,right_margin=.84,top_margin=.86,bottom_margin=.79).items():setattr(s,k,Inches(v))
    for k,size,col in [('Normal',12,'182126'),('Title',20,'202D32'),('Heading 1',16,'932F3E'),('Heading 2',13,'243C46')]:
        st=d.styles[k];st.font.name='Times New Roman';st.font.size=Pt(size);st.font.color.rgb=RGBColor.from_string(col)
        st.font.bold=(k!='Normal');st.paragraph_format.space_after=Pt(5)
        st.paragraph_format.line_spacing=1.45 if k=='Normal' else 1.12
    p=s.footer.paragraphs[0];p.alignment=WD_ALIGN_PARAGRAPH.RIGHT
    f=OxmlElement('w:fldSimple');f.set(qn('w:instr'),'PAGE');p._p.append(f)
    return d
def fmt(x):
    if pd.isna(x):return '—'
    if isinstance(x,(float,np.floating)):
        if 0<abs(x)<.001:return f'{x:.2g}'
        if x.is_integer():return str(int(x))
        return f'{x:.3f}'
    return str(x)
def table(d,headers,rows):
    o=d.add_table(rows=0,cols=len(headers));o.style='Light Shading Accent 1'
    for i,row in enumerate([headers]+list(rows)):
        cells=o.add_row().cells;tr=o.rows[-1]._tr.get_or_add_trPr();tr.append(OxmlElement('w:cantSplit'))
        if i==0:tr.append(OxmlElement('w:tblHeader'))
        for c,v in zip(cells,row):
            p=c.paragraphs[0];p.paragraph_format.line_spacing=1.06;p.paragraph_format.space_after=Pt(3)
            r=p.add_run(fmt(v));r.font.name='Times New Roman';r.font.size=Pt(9);r.bold=i==0
    return o
class Citations:
    def __init__(self):
        keys=json.loads((HERE/'data/refkeys.json').read_text())
        self.refs=dict(zip(keys,ET.parse(str(HERE/'data/references.xml')).findall('.//record'),strict=True))
        self.order=[]
    def add(self,d,s):
        if s.startswith('#'):return d.add_heading(s[1:],2)
        p=d.add_paragraph()
        for part in re.split(r'(\{[\w,]+\}|\[\[.*?\]\])',s):
            if part.startswith('{'):
                records=[]
                for key in part[1:-1].split(','):
                    if key not in self.order:self.order.append(key)
                    i=self.order.index(key)+1;rec=copy.deepcopy(self.refs[key]);rec.find('rec-number').text=str(i);records.append((i,rec))
                disp=','.join(str(i) for i,_ in records);en=ET.Element('EndNote')
                for j,(i,rec) in enumerate(records):
                    c=ET.SubElement(en,'Cite')
                    for tag,val in [('Author',rec.findtext('.//author').split(',')[0]),('Year',rec.findtext('dates/year')),('RecNum',str(i))]:ET.SubElement(c,tag).text=val
                    if j==0:ET.SubElement(ET.SubElement(c,'DisplayText'),'style',face='superscript').text=disp
                    c.append(rec)
                def fld(t):
                    e=OxmlElement('w:fldChar');e.set(qn('w:fldCharType'),t);p.add_run()._r.append(e)
                fld('begin');xml=' ADDIN EN.CITE '+ET.tostring(en,encoding='unicode')+' '
                for i in range(0,len(xml),3500):
                    el=OxmlElement('w:instrText');el.set(qn('xml:space'),'preserve');el.text=xml[i:i+3500];p.add_run()._r.append(el)
                fld('separate');p.add_run(disp).font.superscript=True;fld('end')
            elif part:
                r=p.add_run(part)
                if part.startswith('[['):r.font.italic=True;r.font.color.rgb=RGBColor.from_string('8A582A')
        return p
    def bibliography(self,d,out):
        d.add_heading('References',1);root=ET.Element('xml');rs=ET.SubElement(root,'records')
        for i,k in enumerate(self.order,1):
            rec=copy.deepcopy(self.refs[k]);rec.find('rec-number').text=str(i);rs.append(rec)
            authors=[a.text for a in rec.findall('.//authors/author')]
            authors=', '.join(authors[:3])+(' et al.' if len(authors)>3 else '')
            p=d.add_paragraph();p.paragraph_format.line_spacing=1.05;p.paragraph_format.space_after=Pt(5)
            for val in [f'{i}. {authors} ',rec.findtext('titles/title').rstrip('.')+'. ',rec.findtext('titles/secondary-title')+' ',(rec.findtext('volume') or ''),(':'+rec.findtext('pages') if rec.findtext('pages') else ''),f" ({rec.findtext('dates/year')})."]:
                r=p.add_run(val);r.font.size=Pt(10)
        (out/'flt_EndNote.xml').write_bytes(ET.tostring(root,xml_declaration=True,encoding='UTF-8',pretty_print=True))
def plate(d,k,out,t):
    title,lg=LEGENDS[k];d.add_page_break();d.add_heading(f'Figure {k}. {title}',2)
    d.add_picture(str(out/f'Figure{k}.png'),width=Inches(6.44));d.add_paragraph(lg+(' Grey points show the minimum PLACO+ P per 250-kb bin from the complete scan.' if k=='4' and 'genome_bins' in t else ''))
def compact(d,cols):return d.loc[:,cols].reset_index(drop=True)
def build(t,out,origin,status):
    d=doc();cit=Citations();P=lambda s:cit.add(d,s)
    def section(name):
        d.add_heading(name,1)
        for s in PROSE[name]:P(s.split(' [[AUTHOR |')[0])
    s=t['screen'].set_index('food');c=t['components'];m=t['mri'];obs=t['observed'];mr=t['ivw']
    l=t['coloc'];primary=l[np.isclose(l.p12,1e-5,rtol=1e-8,atol=0)].set_index('pair_food')
    rows=[];fx=[];ox=[]
    for f in FOODS:
        z=s.loc[f];a=obs[(obs.food==f)&(obs.model=='socioeconomic')].iloc[0]
        fx.append(f'{-z.rg:.3f} ({-z.rg-1.96*z.rg_se:.3f}–{-z.rg+1.96*z.rg_se:.3f})')
        ox.append(f'{a.estimate:.3f} ({-a.upper:.3f}–{-a.lower:.3f})')
    rows=[['Participants with observed scores',*[f'{int(obs[obs.food==f].n.iloc[0]):,}' for f in FOODS]],['Degree difference, SD (95% CI)',*ox],['Genetic correlation (95% CI)',*fx]]
    for rel,g in mr.groupby('release',sort=False):rows.append([rel+' instrument estimate (SE)',*[f'{r.estimate:.3f} ({r.se:.3f})' for r in g.itertuples()]])
    rows.append(['Regional P(H4), prior 10⁻⁵',*[f'{primary.loc[f].PP_H4:.4f}' for f in FOODS]])
    d.add_heading(TITLE,0);P('Wenyan Xian and Jie Huang');P('School of Public Health and Emergency Management, Southern University of Science and Technology, Shenzhen, China');P('Correspondence to Jie Huang (huangj@sustech.edu.cn).');P('Article | Behavioural genetics');P('One main table and five main figures');d.add_page_break()
    profile=t['profiles']; paired=t['paired_mri']; both=paired[paired.both_q05]
    n_same=int(both.same_sign.sum());rho=paired.benefit_coffee.corr(paired.benefit_tea,method='spearman')
    regions=t['regions_primary']; high=regions[regions.PP_H4>=.8];shared=high.groupby('shared_lead').pair_food.nunique(); shared=shared[shared==2].index
    d.add_heading('Abstract',1);P(f'What links educational attainment to the amount of sweetness people like in their drinks? We analysed paired UK Biobank ratings of coffee and tea with and without sugar. Educational attainment was genetically correlated with greater relative liking for the unsweetened preparation for both coffee and tea (genetic correlations and 95% confidence intervals, {fx[0]} and {fx[1]}). The correlations were larger with the residual component of education than with the component shared with measured cognitive performance. Participants who preferred either drink unsweetened also reported greater liking for three forms of physical effort, including taking the stairs. Both beverage contrasts colocalized with education at rs1620977 near NEGR1, with one variant in each 95% credible set. Across {len(paired)} MRI measures, {len(both)} were associated with both preferences after correction, and {n_same} had matching directions. These findings link educational attainment to the relative appeal of sweetness and effort. Establishing whether self-control contributes to this relationship requires a direct measure of that behaviour.')
    section('Introduction');section('Aims and hypotheses')
    d.add_heading('Results',1);d.add_heading('Sugar changes the direction of the educational gradient',2)
    P(f'Among {len(s)} food-liking traits screened against education, {int(s.rg_q.lt(.05).sum())} had a genetic correlation passing the within-outcome 5% false discovery threshold (Supplementary Table S1 and Fig. S1). We selected the paired coffee and tea items after reviewing the broader screen. For coffee, the genetic correlations with education were {s.loc["G741"].rg:.3f} without sugar and {s.loc["G740"].rg:.3f} with sugar. For tea they were {s.loc["G858"].rg:.3f} and {s.loc["G857"].rg:.3f}. The within-person contrast isolates one change in preparation and had a similar association across drinks (Fig. 1 and Table 1).')
    P(f'After adjustment for age, sex, centre, household income and area deprivation, degree holders scored {ox[0]} SD higher on the coffee contrast and {ox[1]} SD higher on the tea contrast (95% CIs). The demographic models used the same participants within each drink (Fig. S3). Across other items, the genetic correlations were {s.loc["G853"].rg:.3f} for {s.loc["G853"].food_label.lower()} and {s.loc["G755"].rg:.3f} for {s.loc["G755"].food_label.lower()} (Fig. S2).')
    foodint=t['intake'].pivot(index='intake_field',columns='pair_food',values='rho_unsweet')
    P(f'The preference contrast also tracked what participants reported eating. Correlations with sweets and desserts were {foodint.loc["Sweets and Desserts","G738"]:.3f} for coffee and {foodint.loc["Sweets and Desserts","G855"]:.3f} for tea. Correlations with fruit were {foodint.loc["Fruits","G738"]:+.3f} and {foodint.loc["Fruits","G855"]:+.3f}, respectively (Fig. 1d and Supplementary Table S14). These modest associations concern food groups rather than the amount of sugar added to a particular drink.')
    d.add_heading('Education components and enjoyment of physical effort',2)
    for method,g in c.groupby('method',sort=False):
        vals=' and '.join(f'{DRINK[r.trait1].lower()} {r.delta:.3f} ({r.lower_bound95:.3f} to {r.upper_bound95:.3f})' for r in g.itertuples())
        P(f'The {method.upper()} differences between the NonCog and Cog genetic correlations were {vals}. Intervals use a conservative bound for uncertainty (Fig. 2 and Supplementary Table S4).')
    P('The HDL component differences survived correction for both drinks, including correction across the 187-trait component screen. Under the conservative LDSC uncertainty bound, neither difference reached the two-drink Holm threshold (Supplementary Table S4). Both methods placed NonCog above Cog for each drink. NonCog is the residual from a genetic decomposition of educational attainment.{p7}')
    stairs=profile[profile.trait.eq('liking_stairs')].set_index('pair_food');mins=profile[profile.trait.eq('summed_mvpa')].set_index('pair_food')
    P(f'Participants rated how much they liked taking the stairs, going to the gym and working up a sweat. A one-point increase in relative liking for unsweetened coffee was associated with a {stairs.loc["G738","beta_unsweet"]:.3f}-point increase in liking for stairs (95% CI { -stairs.loc["G738","CI_high"]:.3f} to {-stairs.loc["G738","CI_low"]:.3f}). The corresponding estimate for tea was {stairs.loc["G855","beta_unsweet"]:.3f} ({-stairs.loc["G855","CI_high"]:.3f} to {-stairs.loc["G855","CI_low"]:.3f}). All six drink–activity liking comparisons survived the within-drink profile correction after adjustment including education and total activity. Weekly minutes of moderate-to-vigorous physical activity showed little evidence of association (coffee q = {mins.loc["G738","FDR"]:.2f}, tea q = {mins.loc["G855","FDR"]:.2f}; Fig. 2d and Supplementary Table S15).')
    d.add_heading('Instrument estimates and overlap between GWAS samples',2)
    P('The EA4 and UK Biobank-independent EA2 discovery instruments gave estimates in the same direction for both drinks (Table 1 and Fig. 3). Overlap-corrected estimates and reverse-direction tests are given in Supplementary Table S5. The socioeconomic consequences of schooling and indirect parental genetic effects remain potential sources of association.{p8,p11,p13}')
    dg=t['diagnostics'];dg=dg[dg.source.str.endswith('sensitivity_table.csv') & dg.exposure.eq('edu')].set_index('outcome')
    ow=t['overlap'].pivot(index='pair_food',columns='direction',values='corrected_effect')
    P(f'All five main-release estimators gave positive education-to-preference estimates for both drinks. Instrument effects were heterogeneous (Cochran Q P = {dg.loc["G738","ivw_Q_pval"]:.2g} for coffee and {dg.loc["G855","ivw_Q_pval"]:.2g} for tea). MRlap gave corrected standardized coefficients of {-ow.loc["G738","reverse"]:.3f} and {-ow.loc["G855","reverse"]:.3f} in this direction. Evidence in the opposite direction was weaker: coffee had five conventional instruments, and the tea estimate relied on a single variant (Fig. 3 and Supplementary Table S16).')
    d.add_heading('Two shared regional leads differ in variant-level resolution',2)
    cs=t['scans'].set_index('pair_food')
    P(f'PLACO+ tested {int(cs.loc["G738","n_tested"]):,} coffee–education and {int(cs.loc["G855","n_tested"]):,} tea–education variants, with {int(cs.loc["G738","n_P_lt_5e8"]):,} and {int(cs.loc["G855","n_P_lt_5e8"]):,} respectively below 5 × 10⁻⁸. At a shared-variant prior of 10⁻⁵, {sum(high.pair_food=="G738")} of {sum(regions.pair_food=="G738")} coffee windows and {sum(high.pair_food=="G855")} of {sum(regions.pair_food=="G855")} tea windows reached P(H4) ≥ 0.8. The two sets had {len(shared)} lead variants in common (Fig. 4a–c and Supplementary Tables S17 and S18).')
    other=high[high.shared_lead.eq('rs9540718')].set_index('pair_food')
    if all(f in other.index for f in FOODS):
        P(f'At the chromosome 13 locus, rs9540718 was the top variant in both comparisons, with regional P(H4) = {other.loc["G738","PP_H4"]:.3f} and {other.loc["G855","PP_H4"]:.3f}. Conditional on sharing, the top variant accounted for only {100*other.loc["G738","PP_SNP_given_H4"]:.1f}% and {100*other.loc["G855","PP_SNP_given_H4"]:.1f}% of the posterior probability. The two 95% credible sets contained {int(other.loc["G738","credible_set_size"])} and {int(other.loc["G855","credible_set_size"])} variants. At chromosome 1, each 95% credible set contained rs1620977 alone. Its conditional posterior probabilities were {primary.loc["G738","PP_SNP_given_H4"]:.5f} for coffee and {primary.loc["G855","PP_SNP_given_H4"]:.5f} for tea.')

    v=t['variant'].iloc[0]
    P(f'At the primary prior of 10⁻⁵, the posterior probability of a shared signal with education was {primary.loc["G738"].PP_H4:.4f} for coffee and {primary.loc["G855"].PP_H4:.4f} for tea. The most probable shared variant at chromosome 1 was rs1620977 (Fig. 4c,d). Both comparisons used the same education GWAS. At chr1:72,263,459 (GRCh38), the education-increasing allele was A (A versus G, β = {v.BETA:.5f}, SE = {v.SE:.5f}, P = {v.P:.3g}). The sign of the rating effect at this individual variant requires separate harmonization.')
    P('The A allele was nominally associated with higher NEGR1 expression in cerebral cortex (normalized effect size, NES = +0.068, P = 0.0367, n = 205). The same allele was associated with lower RPL31P12 expression in cerebellum (NES = −0.541, P = 2.62 × 10⁻⁷) and cerebellar hemisphere (−0.497, P = 2.84 × 10⁻⁵). It was also associated with higher NEGR1 expression in oesophageal muscularis (+0.132, P = 2.32 × 10⁻⁴). The two cerebellar samples may share donors (Fig. S7b and Supplementary Table S7).{p29}')
    P('In SingleBrain, the lead NEGR1 cis-eQTL in oligodendrocyte precursor cells (OPCs) was rs12725081 (q = 4.91 × 10⁻²⁵). In astrocytes, the lead was rs12724444 (q = 3.16 × 10⁻¹²). Both findings demonstrate strong regulation of NEGR1 in glia (Fig. S7c and Supplementary Table S8). Neither lead is rs1620977. A search of the OPC nominal table by rsID and position returned no row for rs1620977. The available observations do not determine whether the behavioural and glial signals share a causal variant.{cells}')
    expr=t['expr_coloc']
    if 'tissue' in expr:
        brain=expr[expr.tissue.isin(['BrainMeta_Cortex','SingleBrain_OPC','SingleBrain_Astrocytes']) & expr.status.eq('ok')]
        if len(brain):
            brain=brain[pd.to_numeric(brain.chr,errors="coerce").eq(1) & pd.to_numeric(brain.start,errors="coerce").le(72263459) & pd.to_numeric(brain.end,errors="coerce").ge(72263459)]
        for r in brain.itertuples():
            P(f'For the {DRINK[r.pair_food].lower()} window, {r.tissue.replace("_"," ")} NEGR1 expression and {r.comparison.split(" /")[0]} yielded P(H4) = {r.PP_H4:.3g} and P(H3) = {r.PP_H3:.3g} across {int(r.n_shared)} matched variants (expression SD 1, shared prior 10⁻⁵).')
    if 'ag2' in t:
        focal=t['ag2'][t['ag2'].gene_name.isin(['NEGR1','RPL31P12']) & (t['ag2'].active_score>1.25)]
        if len(focal):
            x=focal.loc[focal.lnfc_A_vs_G.abs().idxmax()];P(f'Among {len(focal)} active candidate-gene track results, the largest absolute AlphaGenome 2 predicted change for A versus G was {x.lnfc_A_vs_G:+.4f} natural-log units for {x.gene_name} in {x.condition_label}. All returned tracks are provided in Supplementary Table S9.{ "{ag2}" }')
        else:P('No returned track for either candidate exceeded the specified baseline activity cutoff. All predictions are recorded in Supplementary Table S9.{ag2}')
    else:P('[[AlphaGenome 2 | Variant-specific expression scores for A versus G are pending. Report the cell condition, transcript, signed log fold change and baseline activity in Supplementary Table S9.]]{ag2}')
    ledger = t.get('brain_panel_status')
    if ledger is not None and 'n_valid_smr' in ledger:
        cortex = ledger[ledger.Tissue.eq('BrainMeta_Cortex')]
        for food, group in cortex.groupby('pair_food'):
            tested = group.set_index('Trait').n_valid_smr
            if {food,'edu'} == set(tested.index) and tested.notna().all():
                P(f'In bulk cerebral cortex, SMR returned valid estimates for {int(tested[food]):,} probes for the {DRINK[food].lower()} contrast and {int(tested["edu"]):,} for educational attainment.')
    if len(t['smr']):
        stringent=t['smr'][t['smr'].both_bonferroni_pass.astype(str).str.lower().isin(['1','1.0','true'])]
        hits=', '.join(f'{r.Gene} ({DRINK[r.pair_food].lower()}, {r.Tissue})' for r in stringent.itertuples())
        P(f'Among the matched SMR probes, {len(stringent)} passed both trait-specific within-panel Bonferroni thresholds and both HEIDI screens'+(f', including {hits[:450]}' if hits else '')+'. Blood expression and behavioural colocalizations are shown separately (Fig. S6 and Supplementary Table S10).')
        blood=t['smr'][t['smr'].Tissue.isin(['Whole_Blood','eQTLGen'])]
        fam=stringent[(stringent.pair_food=='G738') & (stringent.Gene=='FAM76B') & (stringent.Tissue=='Whole_Blood')]
        if len(fam)==1:
            r=fam.iloc[0]
            P(f'The two blood panels yielded {len(blood)} nominal matches across the two beverage comparisons. For the FAM76B probe in GTEx whole blood, the adjusted P values were {r.p_Bonferroni_G738:.4g} for coffee and {r.p_Bonferroni_edu:.3g} for education. The corresponding HEIDI P values were {r.p_HEIDI_G738:.3f} and {r.p_HEIDI_edu:.3f}.')
    if len(expr) and {'tissue','comparison','status','PP_H4','PP_H3'}<=set(expr):
        blood_ea=expr[(expr.tissue=='eQTLGen')&(expr.comparison=='edu / expression')&(expr.status=='ok')]
        if len(blood_ea):
            r=blood_ea.iloc[0]
            P(f'At the NEGR1 locus, comparison of eQTLGen expression with educational attainment in the coffee window yielded P(H3) = {r.PP_H3:.3f} and P(H4) = {r.PP_H4:.3g} under the primary prior (Fig. S6).')
    z=t['tissues'];brain=z[z.VARIABLE.str.startswith('Brain_')]
    P(f'Gene-property associations provided a tissue-level comparison independent of choosing NEGR1 as a candidate. Among the {z.VARIABLE.nunique()} GTEx tissues examined per drink, {sum(brain[brain.pair_food=="G738"].P_BH<.05)} brain tissues passed within-scan FDR for coffee and {sum(brain[brain.pair_food=="G855"].P_BH<.05)} for tea. The cerebellar hemisphere ranked first in both scans (Fig. S7a and Supplementary Table S19).')
    d.add_heading('Shared and beverage-specific patterns in adult brain anatomy',2)
    for drink,g in m.groupby('drink'):
        z=g.loc[g.P.idxmin()];P(f'For {drink.lower()}, {sum(g.FDR_exposure_all<.05)} of {len(g)} imaging measures were associated with beverage preference at FDR < 0.05 after adjustment including education. The leading measure was {z.label} (standardized β = {z.benefit:+.4f}, SE = {z.SE_standardized:.4f}, n = {int(z.N):,}).')
    P(f'Across the {len(paired)} matched fields, the Spearman correlation between the two sets of coefficients was {rho:.3f}. At within-drink FDR < 0.05, {len(both)} fields were associated with both preferences and {n_same} had effects in the same direction. The intersection is descriptive because many participants contributed to both analyses. The regional maps and the paired estimates give the distribution of these associations (Fig. 5a–d and Supplementary Table S20).')
    P('Figure S5 shows all 27 tracts for fractional anisotropy and mean diffusivity. The joint-group analysis asks whether degree holders who prefer unsweetened drinks share imaging or molecular features beyond either characteristic alone.')
    if 'fill_counts' in t:
        for row in t['fill_counts'].query('term=="degree_unsweet_vs_nondegree_sweet"').itertuples():P(f'{row.layer}, {row.drink}: {row.q05} of {row.estimable} estimable features passed FDR < 0.05 in the joint-group comparison. The feature estimates and interaction tests accompany Supplementary Table S12.')
    else:P('[[Joint phenotype | Report group sizes and the feature-specific contrasts and interactions for imaging, proteins and metabolites. Supplementary Table S12.]]')
    if 'fill_counts' in t:P('Figure S9 compares the yield of the joint-group and interaction tests by modality.')
    if 'regional_tracks' in t:P('The underlying regional association profiles are shown in Fig. S8.')
    if 'joint_rg' in t:
        for row in t['joint_rg'].query('contrast=="NonCog_minus_Cog"').itertuples():P(f'Joint LDSC gave a difference of {row.estimate:.3f} (95% CI {row.lower:.3f} to {row.upper:.3f}) for {row.drink}.')

    if 'reform' in t:P('The schooling reform, reported intake and group-specific estimates are tabulated in the accompanying S12 worksheets.')
    section('Discussion');section('Methods');section('Ethics and availability')
    d.add_heading('Acknowledgements, funding and contributions',2);P('We thank UK Biobank participants and the investigators who made GWAS and regulatory data available. [[Authors to confirm contributions, funding and competing interests.]]')
    cit.bibliography(d,out);d.add_page_break();d.add_heading('Table 1. Educational attainment and within-drink preference',2);table(d,['Measure','Coffee','Tea'],rows);P('Positive estimates favour the unsweetened preparation. IVW coefficients retain their release-specific scales. P(H4) is the regional posterior probability for a shared variant.')
    for k in ('1','2','3','4','5'):plate(d,k,out,t)
    d.core_properties.title=TITLE;d.core_properties.subject='Educational attainment and relative liking for sweetness';d.save(out/'flt_Main.docx')
    supplement(t,out,status,origin,cit)
def supplement(t,out,status,origin,cit):
    specs=[
     ('S1','Education and all food-liking traits','screen',['food','food_label','rg','rg_se','rg_q']),
     ('S2','Degree status and within-drink preference','observed',['drink','model','n','estimate','se']),
     ('S3','Genome-wide genetic correlations','ldsc_hdl',['trait1','method','rg','rg_se','rg_p']),
     ('S4','Cognitive and residual education components','components',['trait1','method','cog','noncog','delta','max_se']),
     ('S5','Bidirectional sample-overlap correction','overlap',['pair_food','direction','corrected_effect','corrected_effect_se','corrected_effect_p']),
     ('S6','Regional colocalization priors','coloc',['pair_food','n_shared','p12','PP_H4','PP_SNP_given_H4']),
     ('S7','Measured effects of rs1620977 on expression','gtex',['tissue','gene','NES_A_vs_G','p']),
     ('S8','Glial lead cis-eQTLs for NEGR1','singlebrain',['cell','gene','lead','q']),
     ('S9','AlphaGenome 2 expression predictions','ag2',['gene_name','condition_label','lnfc_A_vs_G','active_score']),
     ('S10','Matched SMR and HEIDI probes','smr',['pair_food','Tissue','Gene','both_bonferroni_pass']),
     ('S11','Brain imaging measures','mri',['pair_food','label','N','benefit','FDR_exposure_all']),
     ('S12','Joint phenotype and complementary tests','fill_counts',['layer','drink','term','estimable','q05']),
     ('S13','SMR coverage by outcome','smr_status',['Outcome','Food','Status']),
     ('S14','Food-group intake correlations','intake',['pair_food','intake_field','n','rho_unsweet','p_fdr']),
     ('S15','Behavioural profile and enjoyment of effort','profiles',['pair_food','trait','n','beta_unsweet','FDR']),
     ('S16','Bidirectional instrument estimators','methods',['food','direction','method','nsnp','estimate','pval']),
     ('S17','Genome-wide PLACO+ scans','scans',['pair_food','n_tested','n_hits','n_P_lt_5e8']),
     ('S18','Regional sharing by drink','regions_primary',['pair_food','shared_lead','PP_H4','PP_SNP_given_H4','credible_set_size']),
     ('S19','Tissue expression and genetic association','tissues',['pair_food','VARIABLE','BETA_STD','P_BH']),
     ('S20','Paired imaging effects','paired_mri',['field_id','family','benefit_coffee','benefit_tea','both_q05'])]
    t['smr_status']=status
    d=doc();d.add_heading('Supplementary information',0);d.add_paragraph(TITLE);d.add_heading('Contents',2)
    def contents_line(text):
        line=d.add_paragraph(text)
        line.paragraph_format.line_spacing=1.05
        line.paragraph_format.space_after=Pt(2)
    for i,title,*_ in specs:contents_line(f'Table {i}. {title}')
    for i in figure_keys(t):
        if i.startswith('S'):contents_line(f'Figure {i}. {LEGENDS[i][0]}')
    d.add_page_break();d.add_heading('Supplementary Methods',1)
    for s in PROSE['Supplementary Methods']:cit.add(d,s)
    d.add_heading('Variant, tissue and assay provenance',2)
    d.add_paragraph('GTEx v8 singleTissueEqtl query: chr1_72263459_A_G_b38. The separate Brain_Cortex dyneqtl query used ENSG00000172260.14. Accessed 10 December 2026. SingleBrain was queried by gene and major cell class. Its lead-variant q values are gene-level cis-eQTL findings. The portal Z column is reproduced verbatim in the workbook and is not used for effect orientation.')
    ledger = t.get('brain_panel_status')
    if ledger is not None and 'Tissue' in ledger and ledger.Tissue.eq('BrainMeta_Cortex').any():
        d.add_paragraph('BrainMeta v2 bulk cerebral cortex was the primary tissue for expression follow-up. We tested food liking and education separately and applied Bonferroni correction across all valid probe tests within each trait and panel. We assessed colocalization of each trait with NEGR1 expression in the chromosome 1 window containing rs1620977 when that window was available. The regional analyses matched rsIDs and compatible alleles and used positions from the GRCh38 GWAS. The accompanying workbook reports panel-specific fit status and probe coverage.')
    d.add_paragraph('AlphaGenome 2 inference uses predicted single-cell expression on observed assay tracks, separately for each reference condition. The sign is recoded to A versus G. A missing row in an effect-size-filtered archive is recorded as unavailable. Ranking a predicted effect requires recorded baseline activity. Predictions, measured expression and regional sharing are three separate quantities.')
    d.add_paragraph('Reference sources: https://gtexportal.org/api/v2/redoc · https://singlebrain.nygenome.org/eqtl/ · https://www.alphagenomedocs.com/variant_scoring.html')
    d.add_paragraph('Analysis source: '+origin)
    if 'joint_rg' not in t:d.add_paragraph('[[Pending | Cross-trait sampling-covariance model for education components and direct genetic comparison with delay discounting.]]')
    if 'reform' not in t:d.add_paragraph('[[Pending | Schooling-reform estimates and beverage-specific sugar intake. The available 16 food-group correlations are reported in Table S14.]]')
    d.add_paragraph('Figures 1–5 and S1–S7 can be regenerated from the released workbook. The appendix workbook also includes the individual PLACO+ leads, locus definitions, all priors, gene-mapping calls, MR diagnostics and the complete education-component screen. Optional regional association tracks and joint biomarker contrasts enter the paper when their analysis outputs are supplied.')
    def pending(key):
        return pd.DataFrame({'status':['Awaiting AlphaGenome 2 variant scoring' if key=='ag2' else 'Awaiting analysis output']})
    with pd.ExcelWriter(out/'flt_Source_Tables.xlsx',engine='openpyxl') as w:
        pd.DataFrame([(i,title,key) for i,title,key,_ in specs],columns=['Table','Title','Dataset']).to_excel(w,sheet_name='Contents',index=False)
        for i,title,key,cols in specs:
            x=t.get(key,pending(key));x.to_excel(w,sheet_name=i,index=False)
            d.add_heading(f'Supplementary Table {i}. {title}',2)
            if x.empty or key not in t:d.add_paragraph('[[Pending | '+title+']]');continue
            view=x
            if key=='smr_status':view=x.groupby(['Outcome','Status'],dropna=False).size().rename('Records').reset_index();cols=list(view)
            if key=='smr':view=x.groupby(['pair_food','Tissue']).agg(matched=('Gene','size'),dual_pass=('both_bonferroni_pass',lambda c:c.astype(str).str.lower().isin(['1','1.0','true']).sum())).reset_index();cols=list(view)
            if key=='profiles':view=x[x.trait.isin(['liking_stairs','liking_sweat','liking_gym','summed_mvpa'])]
            if key=='regions_primary':view=x.sort_values('PP_H4',ascending=False).groupby('pair_food').head(3)
            if key=='paired_mri':view=x[x.both_q05].copy();view=view.assign(order=view[['benefit_coffee','benefit_tea']].abs().min(axis=1)).nlargest(8,'order')
            if key=='tissues':view=x.sort_values('P_BH').groupby('pair_food').head(4)
            if key=='screen':view=x.nsmallest(6,'rg_q')
            if key=='mri':view=x.sort_values('P').groupby('drink',group_keys=False).head(2)
            if key=='ag2':view=x.loc[x.gene_name.isin(['NEGR1','RPL31P12'])].sort_values('lnfc_A_vs_G',key=abs,ascending=False)
            headers={'PP_SNP_given_H4':'SNP PP | H4','credible_set_size':'95% set size','intake_field':'Food group','rho_unsweet':'Spearman ρ','beta_unsweet':'Effect, U − S','benefit_coffee':'Coffee β','benefit_tea':'Tea β','both_q05':'Both q < .05','n_P_lt_5e8':'P < 5×10⁻⁸','pair_food':'Drink ID','food':'Food ID','food_label':'Item','rg':'Source rᵍ','rg_se':'SE','rg_q':'q','NES_A_vs_G':'NES (A vs G)','PP_SNP_given_H4':'SNP PP | H4','FDR_exposure_all':'FDR','benefit':'β (U − S)','trait1':'Drink ID','corrected_effect':'Source β','corrected_effect_se':'SE','corrected_effect_p':'P','both_bonferroni_pass':'Dual pass','max_se':'SE bound','q05':'FDR hits','PP_H4':'P(H4)','n_shared':'SNPs'}
            table(d,[headers.get(c,c.replace('_',' ')) for c in cols],view[cols].head(12).itertuples(index=False,name=None))
            note={'screen':'Six leading rows by within-outcome q. All food traits appear in the workbook in their released direction.','observed':'Shown in the unsweetened-minus-sweetened direction.','ldsc_hdl':'Released sweetened-minus-unsweetened direction.','overlap':'Effects retain the released contrast orientation. Figure 3 uses the opposite orientation.','mri':'Two strongest fields within each drink. The workbook contains all tested fields.','smr':'Matched means same probe and tissue with nominal SMR P < 0.05 and HEIDI P > 0.05 for both traits. Dual pass additionally requires Bonferroni-adjusted P < 0.05 for both.','smr_status':'A no_selected_pair row represents no follow-up and is excluded from pair denominators.','singlebrain':'OPCs: rs12725081, q = 4.91 × 10⁻²⁵. Astrocytes: rs12724444, q = 3.16 × 10⁻¹². The q values refer to the specified lead variants.','gtex':'NES is expressed per education-increasing A allele. The cortex row is a separate nominal test.','components':'Positive differences favour NonCog. The source workbook includes conservative intervals and corrected P values.'}
            if key in note:d.add_paragraph(note[key])
            if key in {'intake','profiles','methods','regions_primary','tissues','paired_mri'}:d.add_paragraph('Full results for every included row are in the matching workbook sheet.')
        extras=['target_rg','component_screen','diagnostics','ea2','all_regions','leads','mapped_loci','gene_evidence','genome_bins','regional_tracks','items','ivw','brain_panel_status','expr_coloc','variant','groups','between_drinks','joint_rg','webq','img','prot','met','reform','compare_interaction','compare_degree_unsweet_vs_nondegree_sweet']
        for k in extras:
            if k in t:t[k].to_excel(w,sheet_name={'compare_degree_unsweet_vs_nondegree_sweet':'S12 joint comparisons'}.get(k,k[:31]),index=False)
        for ws in w.book.worksheets:
            ws.freeze_panes='A2';ws.auto_filter.ref=ws.dimensions
            from openpyxl.utils import get_column_letter
            for c in ws[1]:
                values=[ws.cell(r,c.column).value for r in range(1,min(ws.max_row,18)+1)]
                ws.column_dimensions[get_column_letter(c.column)].width=min(52,max(9,max(len(str(v or '')) for v in values)+2))
    for k in figure_keys(t):
        if k.startswith('S'):plate(d,k,out,t)
    d.core_properties.title='Supplementary information — '+TITLE;d.save(out/'flt_Supp.docx')
