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
    title,lg=LEGENDS[k]
    if k=="2" and "components" not in t:
        title="Drink preference, cognitive measures and physical effort"
        lg="The original item scores and the unsweetened contrasts are shown with their genetic correlations. Regression coefficients describe the association of each contrast with cognitive test scores and liking for effortful activities. Component GWAS were unavailable."
    d.add_page_break();d.add_heading(f'Figure {k}. {title}',2)
    d.add_picture(str(out/f'Figure{k}.png'),width=Inches(6.44));d.add_paragraph(lg+(' Grey points show the minimum PLACO+ P per 250-kb bin from the complete scan.' if k=='4' and 'genome_bins' in t else ''))
def compact(d,cols):return d.loc[:,cols].reset_index(drop=True)
def interval(b,se):
    if not (pd.notna(b) and pd.notna(se) and np.isfinite(b) and np.isfinite(se)):return "unavailable"
    return f"{b:.3f} ({b-1.96*se:.3f} to {b+1.96*se:.3f})"

def build(t,out,origin,status):
    d=doc();cit=Citations()
    def P(text):cit.add(d,text)
    s=t["screen"].set_index("food")
    obs=t["observed"].query("model == 'socioeconomic'").set_index("food")
    if obs.index.has_duplicates or not set(FOODS)<=set(obs.index):raise ValueError("Expected one adjusted degree comparison per drink")
    fx=[interval(-s.loc[f,"rg"],s.loc[f,"rg_se"]) for f in FOODS]
    ox=[interval(obs.loc[f,"estimate"],obs.loc[f,"se"]) for f in FOODS]
    n_est=s.rg.notna().sum();n_fdr=s.rg_q.lt(.05).sum()
    paired=t["paired_mri"];both=paired[paired.both_q05]
    d.add_heading(TITLE,0)
    P("Wenyan Xian and Jie Huang")
    P("School of Public Health and Emergency Management, Southern University of Science and Technology, Shenzhen, China")
    P("Correspondence to Jie Huang (huangj@sustech.edu.cn).")
    d.add_heading("Abstract",1)
    P(f"We examined whether educational attainment shares genetic influences with the relative liking of unsweetened and sweetened preparations of coffee and tea. We combined paired UK Biobank ratings with a screen of {len(s)} food-liking phenotypes. Among {n_est} estimable genetic correlations with education, {n_fdr} met a 5% false discovery threshold. The genetic correlations with relative liking for the unsweetened preparation were {fx[0]} for coffee and {fx[1]} for tea (95% confidence intervals). The corresponding adjusted differences between participants with and without a degree were {ox[0]} and {ox[1]} standard deviations. These comparisons concern reported liking. They cannot distinguish the effects of schooling from shared familial or behavioural influences.")
    d.add_heading("Introduction",1)
    for paragraph in json.loads((HERE/"data/background.json").read_text()):P(paragraph)
    d.add_heading("Results",1)
    d.add_heading("Paired ratings and educational attainment",2)
    P(f"The genome-wide screen included {len(s)} foods and drinks. For coffee, genetic correlations with education were {fmt(s.loc['G741','rg'])} without sugar and {fmt(s.loc['G740','rg'])} with sugar. The corresponding estimates for tea were {fmt(s.loc['G858','rg'])} and {fmt(s.loc['G857','rg'])}. We examined the within-drink contrasts after reviewing the broader screen. Table 1 reports the adjusted observational and genetic estimates in a common direction.")
    rows=[["Participants in adjusted model",*[obs.loc[f,"n"] for f in FOODS]],["Degree difference, SD (95% CI)",*ox],["Genetic correlation (95% CI)",*fx]]
    for release,g in t["ivw"].groupby("release",sort=False):
        g=g.set_index("drink")
        rows.append([release+" IVW estimate (95% CI)",*[interval(g.loc[DRINK[f],"estimate"],g.loc[DRINK[f],"se"]) for f in FOODS]])
    d.add_heading("Table 1. Educational attainment and relative liking for unsweetened drinks",2)
    table(d,["Measure","Coffee","Tea"],rows)
    P("Positive estimates indicate greater relative liking for the unsweetened preparation. Instrument estimates retain the scales of the respective education releases.")
    if "components" in t:
        d.add_heading("Components of educational attainment",2)
        for method,g in t["components"].groupby("method",sort=False):
            vals=[DRINK[r.trait1]+" "+interval(r.delta,r.max_se) for r in g.itertuples() if r.trait1 in FOODS]
            if vals:P(f"{method.upper()} differences between the residual and cognitive components, with conservative 95% intervals, were "+", ".join(vals)+".")
    d.add_heading("Genetic instruments and shared regions",2)
    for r in t["ivw"].itertuples():
        P(f"For {r.drink.lower()}, the {r.release} analysis used {fmt(r.instruments)} variants and yielded an inverse-variance weighted estimate of {interval(r.estimate,r.se)}.")
    regions=t["regions_primary"]
    for f in FOODS:
        z=regions[regions.pair_food==f]
        P(f"Among {len(z)} evaluable {DRINK[f].lower()}–education windows, {z.PP_H4.ge(.8).sum()} reached a posterior probability of at least 0.8 for a shared association at the primary prior.")
    focus=t["coloc"]
    for r in focus[np.isclose(focus.p12,1e-5,atol=0)].itertuples():
        P(f"In the {DRINK[r.pair_food].lower()} window spanning rs1620977, the posterior probability of sharing was {fmt(r.PP_H4)}. The highest-ranked shared variant was {r.shared_lead}.")
    if not t["singlebrain"].empty:
        for r in t["singlebrain"].itertuples():
            P(f"For NEGR1 in {r.cell}, the smallest nominal P among {r.variants} variants in the supplied region was {fmt(r.p)} at {r.lead}.")
    d.add_heading("Imaging measures",2)
    P(f"Of {len(paired)} measures assessed for both drinks, {len(both)} passed the within-drink false discovery threshold in both analyses. The coefficients had the same sign for {int(both.same_sign.sum())} of these measures.")
    d.add_heading("Discussion",1)
    P("The within-drink contrast distinguishes a preference for a particular preparation from a general preference for coffee or tea. It remains sensitive to familiarity, bitterness and the way sugar changes aroma. Even a precise association with these scores would provide limited information on the amount of sugar consumed.{p4,p6,p25}")
    P("Educational attainment captures social opportunity, family circumstances and cognitive performance. Population associations may include indirect effects of parental genotypes and assortative mating. Comparison of education releases addresses sensitivity to sample overlap, while within-family designs would address a different source of bias.{p8,p11,p12,p13}")
    P("A genetic correlation estimates genome-wide covariance. Local colocalization evaluates sharing within a selected region under assumptions about the number of causal variants and the prior probability of sharing. Neither analysis establishes a mechanism linking education, preference and gene expression.{o23,o40,o64}")
    P("Both beverage contrasts were selected within the wider food screen. Independent replication and direct measures of delay discounting would help assess the proposed behavioural explanation. Participation and imaging follow-up can select on health and educational attainment.{p3,thorpe,o38,p17}")
    d.add_heading("Methods",1)
    P("We paired ratings of the sweetened and unsweetened forms of each beverage in UK Biobank. For presentation we reversed the direction of the published sweetened-minus-unsweetened contrasts. Individual item scores retain their original direction. The socioeconomic model compared degree holders and other participants with recorded qualifications, adjusting for demographic and socioeconomic covariates.{o41,o14}")
    P("We estimated genetic correlations using linkage disequilibrium score regression and examined high-definition likelihood estimates when available. We applied the Benjamini–Hochberg procedure within the education screen. The interval estimates in Table 1 use 1.96 standard errors.{o54,o55,o52}")
    if "components" in t:P("We estimated correlations with Cog and NonCog separately. For the difference we used the sum of the two standard errors as an upper bound on its sampling standard deviation. NonCog represents the residual genetic component after accounting for measured cognition.{p7}")
    sel=t["provenance"].iloc[0]["instrument_selection"]
    P(f"Instrument selection used {sel} with the source association statistics and an LD reference panel. We compared bidirectional estimates, a separate education discovery release and overlap-corrected estimates. These analyses require assumptions about instrument relevance, confounding and horizontal pleiotropy.{{o39,p9,p10,p13}}")
    P("We used PLACO+ to screen for pleiotropic associations and examined colocalization across regional windows. We evaluated sensitivity to the shared-variant prior around GRCh38 chromosome 1 position 72,263,459. Summary-data-based Mendelian randomization and expression analyses examined evidence for candidate genes in the available panels.{placo,o23,o64,p29,o65}")
    P("We compared food-group intake using rank correlations, modelled associations with activity liking and examined brain imaging measurements separately by drink. For comparison across drinks, imaging records were matched on field identifier.{o42,exercise,o24,o45}")
    if "ag2" in t:P("AlphaGenome 2 scores are expressed as predicted log changes for the A allele relative to G. Model predictions and measured expression associations are reported separately.{ag2}")
    cit.bibliography(d,out)
    for k in figure_keys(t):
        if not k.startswith("S"):plate(d,k,out,t)
    d.core_properties.title=TITLE
    d.save(out/"flt_Main.docx")
    supplement(t,out,origin,status)

def supplement(t,out,origin,status):
    from openpyxl.utils import get_column_letter
    t=dict(t,smr_status=status)
    d=doc();d.add_heading("Supplementary information",0);d.add_paragraph(TITLE)
    d.add_heading("Orientation and analysis coverage",1)
    d.add_paragraph("The source screen retains the original contrast. Coefficients labelled as unsweetened contrasts reverse its sign, with standard errors unchanged. Each workbook sheet contains the complete corresponding table. Short extracts below follow the source row order.")
    d.add_paragraph("The expression lookup uses the specified GTEx v8 inputs and reports the lowest nominal cis-association P value in each available SingleBrain region. Gene-level adjusted q values cannot be derived from these regional minima.")
    d.add_paragraph("Analysis directory "+origin)
    keys=["screen","observed","ldsc_hdl","components","overlap","smr","singlebrain","gtex","mri","availability","smr_status","ag2","intake","profiles","methods","scans","regions_primary","tissues","paired_mri"]
    keys=[k for k in keys if k in t]+[k for k in t if k not in keys]
    tables=[(f"S{i}",k,len(t[k])) for i,k in enumerate(keys,1) if isinstance(t[k],pd.DataFrame)]
    with pd.ExcelWriter(out/"flt_Source_Tables.xlsx",engine="openpyxl") as writer:
        pd.DataFrame(tables,columns=["Sheet","Dataset","Rows"]).to_excel(writer,sheet_name="Contents",index=False)
        for sh,k,n in tables:
            x=t[k].copy()
            for col in x.select_dtypes(include="object"):
                x[col]=x[col].map(lambda v:json.dumps(v,ensure_ascii=False) if isinstance(v,(dict,list,tuple)) else v)
            x.to_excel(writer,sheet_name=sh,index=False)
            display={"screen":"food food_label rg rg_se rg_q","observed":"drink model n estimate se","components":"trait1 method delta max_se","singlebrain":"cell gene lead p variants","gtex":"tissue gene NES_A_vs_G p","ivw":"drink release instruments estimate se","regions_primary":"pair_food shared_lead PP_H4","paired_mri":"field_id benefit_coffee benefit_tea both_q05","smr_status":"Outcome Food Status","availability":"source status","smr":"pair_food Tissue Gene p_SMR","overlap":"pair_food direction corrected_effect corrected_effect_se","ldsc_hdl":"trait1 method rg rg_se","intake":"pair_food intake_field rho_unsweet p_fdr","profiles":"pair_food trait n beta_unsweet FDR","methods":"food method nsnp estimate pval","scans":"pair_food n_tested n_hits n_P_lt_5e8","tissues":"pair_food VARIABLE BETA_STD P_BH"}
            if k not in display:continue
            d.add_heading(f"Table {sh}. "+k.replace("_"," ").capitalize(),2)
            cols=[c for c in display[k].split() if c in x]
            if not n or not cols:
                d.add_paragraph("No estimates in this run.")
                continue
            table(d,[c.replace("_"," ") for c in cols],x[cols].head(8).itertuples(index=False,name=None))
        for ws in writer.book.worksheets:
            ws.freeze_panes="A2";ws.auto_filter.ref=ws.dimensions
            for c in ws[1]:
                vals=[ws.cell(r,c.column).value for r in range(1,min(ws.max_row,18)+1)]
                ws.column_dimensions[get_column_letter(c.column)].width=min(55,max(10,max(len(str(v or "")) for v in vals)+2))
    for k in figure_keys(t):
        if k.startswith("S"):plate(d,k,out,t)
    d.save(out/"flt_Supp.docx")
