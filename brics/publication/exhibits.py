"""Standalone Word displays from refreshed tables, captions and plots. Standard library only."""
import csv,json,struct,zipfile
from xml.sax.saxutils import escape
from pathlib import Path

def write(out):
    out=Path(out);caps=json.loads((out/'captions.json').read_text())
    titles=json.loads((out/'tables/titles.json').read_text())
    parts=[];rels=[];media=[]
    base='http://schemas.openxmlformats.org/officeDocument/2006/relationships/'
    def para(text,pt=22,colour='243944',bold=False,new=False,after=115):
        parts.append('<w:p><w:pPr>'+('<w:pageBreakBefore/>' if new else '')+
            f'<w:spacing w:after="{after}"/></w:pPr><w:r><w:rPr><w:rFonts w:ascii="Arial" w:hAnsi="Arial"/>'+
            ('<w:b/>' if bold else '')+f'<w:color w:val="{colour}"/><w:sz w:val="{pt}"/></w:rPr>'+
            '<w:t>'+escape(str(text))+'</w:t></w:r></w:p>')
    def picture(key):
        p=out/(key+'.png')
        i=len(media)+1;media.append(p)
        w,h=struct.unpack('>II',p.read_bytes()[16:24]);cx=5970000;cy=int(h*cx/w)
        rels.append(f'<Relationship Id="rId{i}" Type="{base}image" Target="media/{p.name}"/>')
        parts.append(f'''<w:p><w:r><w:drawing><wp:inline><wp:extent cx="{cx}" cy="{cy}"/><wp:docPr id="{i}" name="{key}"/>
<a:graphic><a:graphicData uri="http://schemas.openxmlformats.org/drawingml/2006/picture">
<pic:pic><pic:nvPicPr><pic:cNvPr id="{i}" name="{key}"/><pic:cNvPicPr/></pic:nvPicPr>
<pic:blipFill><a:blip r:embed="rId{i}"/><a:stretch><a:fillRect/></a:stretch></pic:blipFill>
<pic:spPr><a:xfrm><a:off x="0" y="0"/><a:ext cx="{cx}" cy="{cy}"/></a:xfrm>
<a:prstGeom prst="rect"><a:avLst/></a:prstGeom></pic:spPr></pic:pic></a:graphicData></a:graphic>
</wp:inline></w:drawing></w:r></w:p>''')
    def table(i):
        key='TableS'+str(i) if i else 'Table1'
        label=f'Supplementary Table {i}' if i else 'Table 1'
        para(label+' | '+titles[i],26,'14394E',True,True,205)
        with open(out/'tables'/(key+'.csv'),encoding='utf-8',newline='') as f:rows=list(csv.reader(f))
        size=[max([7]+[len(s) for s in col]) for col in zip(*rows)]
        widths=[int(9420*s/sum(size)) for s in size]
        parts.append('<w:tbl><w:tblPr><w:tblW w:w="9420" w:type="dxa"/><w:tblLayout w:type="fixed"/></w:tblPr><w:tblGrid>'+
                     ''.join(f'<w:gridCol w:w="{w}"/>' for w in widths)+'</w:tblGrid>')
        for j,row in enumerate(rows):
            parts.append('<w:tr><w:trPr><w:cantSplit/>'+('<w:tblHeader/>' if not j else '')+'</w:trPr>')
            bg='16394D' if j==0 else ('E6F3F2' if j%2 else 'F9FAFB')
            for w,x in zip(widths,row):
                parts.append(f'<w:tc><w:tcPr><w:tcW w:w="{w}" w:type="dxa"/><w:shd w:fill="{bg}"/></w:tcPr>')
                para(x,16,'FFFFFF' if j==0 else '16394D',not j,False,75)
                parts.append('</w:tc>')
            parts.append('</w:tr>')
        parts.append('</w:tbl>')
        para(['Weights refer to the discovery source. Intervals are paired by family.',
              'The roster includes participants with genetic profiles. Evaluation requires an observed phenotype.',
              'Threshold counts are based on ranked training variances.',
              'Standardized adjustments are on the trait scale for continuous outcomes and on the logit scale for diabetes.',
              'C and D identify contiguous and dispersed groups. Within each seed, consensus is compared to groups with identical SNP counts. The indicated difference is consensus minus control.',
              'Drop or keep operations change both arms. Gain is the difference in predictive R² or AUROC. The interval applies to MSE reduction or the Brier reduction multiplied by 100,000 for diabetes.',
              'Loss is the mean squared error or Brier score. AP denotes average precision.',
              'The calibrated stack can include DiscoDivas itself.',
              'Predictive R² gain equals the sum of the last three terms before rounding.',
              'The outcome is squared error above the calibration 80th percentile.',
              'Negative differences favour the first model.',
              'Participants in all maps are compared with the union or the mean set size. All study partitions are included.'][i],19,'40606C')
    def fig(i,sup):
        k=('FigureS' if sup else 'Figure')+str(i)
        para(('Supplementary Fig. ' if sup else 'Fig. ')+str(i)+' | '+caps[k]['title'],26,'14394E',True,True,175)
        picture(k);para(caps[k]['legend'],20)
    para('BRICS   /   Graphical abstract',28,'14394E',True);picture('brics_GraphicalAbstract')
    table(0)
    for i in range(1,6):fig(i,False)
    for i in range(1,12):table(i)
    for i in range(1,11):fig(i,True)
    import prsformer_summary
    para("Exploratory benchmark | PRSformer",26,"14394E",True,True,175)
    para("All comparisons use the same evaluable TEST families within each trait. Differences are comparator minus PRSformer, with paired 95% family bootstrap intervals. Positive values favour the comparator. These models can have different inputs.",20)
    for line in prsformer_summary.lines(out/'source_data'):
        strong=any(line.startswith(t+" |") for t in ("height","ldl","t2dm"))
        para(line,20,"125E66" if strong else "243944",strong,False,130)
    body=''.join(parts)
    ns='http://schemas.openxmlformats.org'
    relns=f'{ns}/package/2006/relationships'
    doc=f'''<w:document xmlns:w="{ns}/wordprocessingml/2006/main" xmlns:r="{base[:-1]}" xmlns:a="{ns}/drawingml/2006/main" xmlns:wp="{ns}/drawingml/2006/wordprocessingDrawing" xmlns:pic="{ns}/drawingml/2006/picture"><w:body>{body}<w:sectPr><w:pgSz w:w="11906" w:h="16838"/><w:pgMar w:top="1100" w:bottom="1100" w:left="1220" w:right="1220"/></w:sectPr></w:body></w:document>'''
    with zipfile.ZipFile(out/'brics_Displays.docx','w',compression=zipfile.ZIP_DEFLATED) as z:
        z.writestr('[Content_Types].xml',f'<Types xmlns="{ns}/package/2006/content-types"><Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/><Default Extension="png" ContentType="image/png"/><Default Extension="xml" ContentType="application/xml"/><Override PartName="/word/document.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.document.main+xml"/></Types>')
        z.writestr('_rels/.rels',f'<Relationships xmlns="{relns}"><Relationship Id="rId1" Type="{base}officeDocument" Target="word/document.xml"/></Relationships>')
        z.writestr('word/document.xml',doc)
        z.writestr('word/_rels/document.xml.rels',f'<Relationships xmlns="{relns}">'+''.join(rels)+'</Relationships>')
        for p in media:z.write(p,'word/media/'+p.name)
