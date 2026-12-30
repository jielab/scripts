"""Rebuild the numerical reference from Akbari et al. Supplementary Figs S5.1–80.
Run once with PyMuPDF on the NIHMS2168269 Supplementary Information PDF.
Only the numerical reference is needed on a compute node.
"""
import fitz, re,sys,csv
from pathlib import Path
def group(d,start):
    out=[]
    for j in range(40):
        p=d[start+j]; txt=p.get_text()
        for n,ax,label,c,bp,a,b,anc,s,x in re.findall(r'(\d+)\s+\|X\| = (\S+)\s+([^\n]+)\nchr(\d+):(\d+) \(([^>]+)>([^)]+)\), Anc=(\S+)\s+s=([^%]+)%[^\n]*?, X=([^,]+),',txt):
            rs=label.split(', ')[-1]
            out.append((int(n),'chr'+c,int(bp),rs,a,b,anc,float(s),float(x),float(ax)))
    return out
def read_leads(pdf,output):
    d=fitz.open(pdf)
    first=group(d,48);second=group(d,88)
    missing=set(range(1,480))-set(z[0] for z in first)
    if missing: raise ValueError('Check PDF labels '+str(sorted(missing)))
    assert first==second and [z[0] for z in first]==list(range(1,480))
    assert all(abs(row[-2])==row[-1] and row[-1]>=5.45 for row in first)
    with open(output,'w') as f:
        t=csv.writer(f,delimiter='\t',lineterminator='\n')
        t.writerow('panel_id chrom pos37 rsid from_base to_base ancestral s_percent X absX'.split())
        t.writerows(first)

"""Build the reciprocal GRCh38 site map from the GRCh37 supplementary reference.
The result is a positional control only. No genotypes inferred by liftover.
"""
import gzip,sys,bisect,pandas as pd
from collections import defaultdict
def conv(path,keys):
    hit=defaultdict(list)
    bychr=defaultdict(list)
    for c,p in set(keys): bychr[c].append(p-1)
    for v in bychr.values():v.sort()
    with gzip.open(path,'rt') as f:
        for line in f:
            fields=line.split()
            if not fields:continue
            if fields[0]=='chain':
                _,_,c,_,strand,i,_,dst,sz,ori,j,_,_=fields
                assert strand=='+'
                i,j,sz=int(i),int(j),int(sz)
                pos=bychr[c];continue
            size=int(fields[0])
            for p in pos[bisect.bisect_left(pos,i):bisect.bisect_left(pos,i+size)]:
                off=j+p-i
                hit[c,p+1].append((dst,off+1 if ori=='+' else sz-off,ori))
            if len(fields)>1:i+=size+int(fields[1]);j+=size+int(fields[2])
    return {k:v[0] for k,v in hit.items() if len(v)==1}
def lift_leads(source,chain,reverse,output):
    d=pd.read_table(source,keep_default_na=False)
    keys=list(zip(d.chrom,d.pos37))
    forward=conv(chain,keys)
    back=conv(reverse,[(a,b) for a,b,_ in forward.values()])
    def lift(k):
        if k not in forward:return None,'NA'
        c,p,o=forward[k]
        if c!=k[0] or back.get((c,p))!=(*k,o):return None,'NA'
        return p,o
    d['pos38'],d['strand']=zip(*map(lift,keys));d['pos38']=d.pos38.astype('Int64')
    d.to_csv(output,sep='\t',index=False,na_rep='NA')

"""Read the black, unsmoothed frequency data at 9 bin centres in Supplementary
Figures S5.1-S5.40 (NIHMS2168269). Each panel has a separate vertical scale.
No use of the extrapolated sparse tail beyond 9 ka, or of present-day values.
"""
from pathlib import Path
import fitz,numpy as np,pandas as pd,sys,re

def read_page(p):
    drawings=p.get_drawings()
    words=p.get_text('words')
    boxes=[x['rect'] for x in drawings if x['type']=='f' and len(x['items'])==1 and abs(x['rect'].width-120.342)<.1 and abs(x['rect'].height-103.243)<.1]
    for r in sorted(boxes,key=lambda a:(round(a.y0),a.x0)):
        ticks=[x['rect'].y0 for x in drawings if x['type']=='s' and len(x['items'])==1 and abs(x['rect'].x0-r.x0)<.02 and abs(x['rect'].x1-r.x1)<.02 and x['rect'].height<.02 and r.y0-.01<=x['rect'].y0<=r.y1+.01 and .45<x['color'][0]<.55]
        labels=[((y+v)/2,float(w)) for x,y,u,v,w,*_ in words if abs(u-r.x0+3.04)<.5 and r.y0-.5<=(y+v)/2<=r.y1+.5 and re.fullmatch(r'[01](?:\.\d+)?',w)]
        grid=[]
        for t in ticks:
            vals=[w for y,w in labels if abs(y-t)<.2]
            if len(vals)==1:grid.append((t,vals[0]))
        if len(grid)<3:raise ValueError((p.number,r,ticks,labels))
        yy,ff=zip(*sorted(grid))
        a,b=np.polyfit(yy,ff,1)
        assert a<0 and max(abs(a*np.array(yy)+b-ff))<.00001
        curves=[x for x in drawings if x['type']=='s' and len(x['items'])>=80 and abs(x['rect'].x1-r.x1)<.02 and x['rect'].width>r.width and x['color'][0]<.05 and r.y0-.02<=x['items'][0][1].y<=r.y1+.02]
        assert len(curves)==1,(p.number,r,len(curves))
        epochs={}
        for op,u,v in curves[0]['items']:
            assert op=='l'
            bp=(r.x1-u.x)*10000/r.width
            if bp>9001:break
            if abs(bp-round(bp))<.05 and round(bp)%1000==500:
                freq=(a*u.y+b)*100
                assert -.0005<=freq<=100.0005
                epochs[round(bp)]=round(float(np.clip(freq,0,100)),3)
        assert sorted(epochs)==list(range(500,9000,1000)),(p.number,epochs)
        yield epochs

def extract(pdf,ref):
    d=fitz.open(pdf)
    out=[]
    for j in range(40):
        p=d[48+j]
        rows=ref.iloc[12*j:12*j+12]
        results=list(read_page(p))
        assert len(results)==len(rows),(p.number,len(results),len(rows))
        for x,raw in zip(rows.itertuples(index=False),results):
            assert x.rsid in p.get_text()
            out.extend([(x.panel_id,x.rsid,bp,y) for bp,y in raw.items()])
    return pd.DataFrame(out,columns=['panel_id','rsid','bp','published_approx_pct'])

def fig3(pdf,output):
    doc=fitz.open(pdf);p=doc[4];d=p.get_drawings()
    ids=['rs3891176','rs8176746','rs11803731','rs34536443','rs3135388','rs1800562']
    assert all(rs in p.get_text() for rs in ids)
    boxes=[x['rect'] for x in d if x['type']=='f' and len(x['items'])==1 and abs(x['rect'].width-55.96)<.05 and abs(x['rect'].y0-81.15)<.05]
    assert len(boxes)==6
    out=[]
    for k,r in enumerate(sorted(boxes,key=lambda r:r.x0)):
        curves=[a for a in d if a['type']=='s' and 10<=len(a['items'])<90 and a['rect'].width>6
                and a['rect'].x0>=r.x0-.01 and a['rect'].x1<=r.x1+.01 and a['rect'].y0>=r.y0-.01 and a['rect'].y1<=r.y1+.01]
        assert len(curves)==1+int(k>=3)
        y0,y1=[(0,25),(0,12),(15,55),(0,12),(0,17.5),(0,6)][k]
        points=[]
        for c in curves:
            for op,u,v in c['items']:
                assert op=='l'
                for pt in (u,v):points.append(((r.x1-pt.x)*9000/r.width,y0+(r.y1-pt.y)*(y1-y0)/r.height))
        x,y=zip(*sorted(points));assert min(x)<2 and max(x)>8998
        for bp in range(500,9000,1000):
            out.append([ids[k],bp,round(float(np.interp(bp,x,y)),2)])
    pd.DataFrame(out,columns=['rsid','bp','figure3_approx_pct']).to_csv(output,index=False,sep='\t')

if __name__=='__main__':
    import argparse
    cli=argparse.ArgumentParser(description='Rebuild numerical controls from the original paper and supplement.')
    for name in ('article_pdf','supplement_pdf','chain37to38','chain38to37','out'):
        cli.add_argument(name,type=Path)
    a=cli.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    leaves=a.out/'akbari479.tsv'
    read_leads(a.supplement_pdf,leaves)
    lift_leads(leaves,a.chain37to38,a.chain38to37,a.out/'akbari479_hg38.tsv')
    extract(a.supplement_pdf,pd.read_table(leaves,keep_default_na=False)).to_csv(a.out/'akbari_windows.tsv',index=False,sep='\t')
    fig3(a.article_pdf,a.out/'akbari_fig3.tsv')
