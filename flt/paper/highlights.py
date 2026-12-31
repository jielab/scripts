"""Draw the FLT review figure from current aggregate GWAS results.
Usage: ./flt.paper.sh highlights --dir-output /work/sph-huangj/analysis/flt
"""
from pathlib import Path
import argparse
import os, json, tempfile, hashlib
import fcntl
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from matplotlib import patches as pat
from matplotlib.path import Path as MPath
from contrast_audit import analyse, PAIRS

def draw(q,e,bev,sizes,ntraits,out,stem='FLT_Graphical_Abstract'):
    mpl.rcParams.update({'font.family':'DejaVu Sans','pdf.fonttype':42,'ps.fonttype':42,
                         'lines.solid_capstyle':'round','axes.unicode_minus':True})
    navy='#102D41'
    ink='#29495B'
    muted='#506876'
    rule='#C8D8D9'
    orange='#AF4E2B'
    green='#00766D'
    red='#B53C51'
    blue='#2A639A'
    purple='#814995'
    paper='#FFFEFA'
    fig=plt.figure(figsize=(17.2,11.8),facecolor=paper)
    ax=fig.add_axes([0,0,1,1])
    ax.set_xlim(0,1720)
    ax.set_ylim(1180,0)
    ax.axis('off')
    def tx(a,b,s,sz=15,clr=navy,w=False,align='left',**kw):
        ax.text(a,b,s,color=clr,fontsize=sz,weight='bold' if w else 'normal',
                ha=align,va='center',**kw)
    def line(a,b,c,d,col=rule,lw=1,z=1,**kw):
        ax.plot([a,c],[b,d],color=col,lw=lw,zorder=z,**kw)
    def dot(a,b,col,r=120,marker='o'):
        ax.scatter(a,b,c=col,s=r,marker=marker,linewidths=1.25,edgecolors=paper,zorder=5)
    def cup(a,b,clr,tea=False):
        ax.add_patch(pat.Ellipse((a+5,b+40),136,12,fc='#E4E7E2'))
        ax.add_patch(pat.Ellipse((a+42,b-4),40,40,fill=False,ec=clr,lw=5))
        p=[(a-48,b-21),(a-45,b+26),(a-18,b+33),(a+18,b+33),(a+44,b+26),(a+46,b-21),(a-48,b-21)]
        ax.add_patch(pat.PathPatch(MPath(p,[1,3,3,2,3,3,2]),fc=clr,ec=clr,lw=2))
        ax.add_patch(pat.Ellipse((a-1,b-21),94,26,fc=paper,ec=clr,lw=2))
        ax.add_patch(pat.Ellipse((a-1,b-19),80,17,fc='#CB8732' if tea else '#6E301B'))
        ax.add_patch(pat.Arc((a-3,b-9),70,64,theta1=116,theta2=164,lw=2.5,color='#FFE9CB'))
        if tea:
            line(a+14,b-15,a+23,b+4,'#F5DD95',1.9,3)
            ax.add_patch(pat.Rectangle((a+16,b+4),15,15,angle=-11,fc='#FFDB81',zorder=4))
        else:
            ax.add_patch(pat.Ellipse((a-2,b+6),12,20,angle=30,fc='#FFEAC8'))
            line(a-7,b+12,a+2,b-1,orange,1.4,3)
        for dx in (-12,9):
            ax.add_patch(pat.PathPatch(MPath([(a+dx,b-44),(a+dx+11,b-54),(a+dx-9,b-56),(a+dx,b-67)],
                                             [1,4,4,4]),ec=clr,alpha=.48,fc='none',lw=1.9))
    def num(x):return f'{x:.3f}'.replace('-','−')
    def ci(r):return num(r.lower)+'–'+num(r.upper)
    def heading(x,y,idx,title):
        tx(x,y,idx,18,orange,True)
        tx(x+44,y,title,20.4,navy,True)
    def key(x,y,label,col,mark='o'):
        dot(x,y,col,104,mark)
        tx(x+18,y,label,14.3,col,True)
    def size(i):
        z=sizes.loc[i]
        if z.N_min!=z.N_max:raise ValueError('Update figure for variable sample sizes')
        return f'{int(z.N_min):,}'
    def interval(f,y,r,col,symbol='o'):
        l,h=f(r.lower),f(r.upper)
        line(l,y,h,y,col,2.5,4)
        for p in [l,h]:line(p,y-5,p,y+5,col,1.5,4)
        dot(f(r.estimate),y,col,149,symbol)
    def ticks(f,vals,y0,y1,yo):
        for t in vals:
            c=muted if t==0 else rule
            line(f(t),y0,f(t),y1,c,.95 if t==0 else .65)
            tx(f(t),yo,f'{t:g}'.replace('-','−'),12.8,muted,align='center')
    # Title and data sources
    tx(56,39,f'EDUCATIONAL ATTAINMENT GWAS    (n = {size("edu")})       /       {ntraits} FOOD-LIKING TRAITS',13.4,green,True)
    tx(1660,39,'XIAN AND HUANG',13,muted,True,'right')
    tx(53,95,'Shared genetic influences on educational attainment',32.5,navy,True)
    tx(53,151,'and preference for unsweetened coffee and tea',32.5,navy,True)
    line(56,200,1663,200,navy,1.5)
    line(855,229,855,574)
    line(56,609,1663,609,rule,1.25)
    line(855,645,855,1010)
    # A. Four marginal correlations from the screen
    flip=all(bev.loc[a,'rg']<0<bev.loc[b,'rg'] for a,b in [('G740','G741'),('G857','G858')])
    heading(56,243,'A','The sign changes with preparation' if flip else 'With and without sugar')
    tx(56,284,'Genetic correlation with years of schooling',15.3,ink)
    key(223,334,'With sugar',red,'s')
    key(498,334,'Without sugar',green)
    fa=lambda v:459+735*v
    ticks(fa,[-.3,-.2,-.1,0,.1,.2,.3,.4],365,550,575)
    for i,(lab,s,u) in enumerate([('Coffee','G740','G741'),('Tea','G857','G858')]):
        y=420+104*i
        tx(56,y,lab,18,ink,True)
        line(fa(bev.loc[s].rg),y,fa(bev.loc[u].rg),y,'#AFC5C5',2.7)
        for k,cl,marker in [(s,red,'s'),(u,green,'o')]:
            r=bev.loc[k].rename({'rg':'estimate'})
            interval(fa,y,r,cl,marker)
            tx(fa(r.estimate),y-29,num(r.estimate),16.4,cl,True,'center')
    # B. Released within-person difference score GWAS
    heading(899,243,'B','A preference shared across drinks' if q.loc['coffee_tea_rg','lower']>0 else 'Preference across drinks')
    tx(899,284,'Each person’s rating without sugar minus their rating with sugar',14.7,ink)
    cup(1004,399,orange)
    cup(1543,399,green,True)
    for left,right,cl in [(1086,1160,orange),(1386,1464,green)]:
        line(left,393,right,393,cl,1.9)
        for p in [left,right]:dot(p,393,cl,54)
    for xx,lab,i,cl in [(1004,'Coffee','G738',orange),(1543,'Tea','G855',green)]:
        tx(xx,469,lab,16.4,cl,True,'center')
        tx(xx,499,'n = '+size(i),13.5,muted,False,'center')
    d=q.loc['coffee_tea_rg']
    tx(1274,342,'Genetic correlation',14.1,ink,True,'center')
    tx(1274,394,num(d.estimate),38.4,navy,True,'center')
    tx(1274,445,'95% CI  '+ci(d),14.7,ink,False,'center')
    line(901,526,1661,526)
    d=q.loc['common_EA']
    tx(899,563,'Combined preference and schooling',14.4,ink,True)
    tx(1388,563,num(d.estimate),18.5,green,True,'center')
    tx(1662,563,'95% CI  '+ci(d),13.8,ink,False,'right')
    # C. Compare like with like using just the four ratings in both rows.
    heading(56,661,'C','Preference and overall liking')
    tx(56,704,'Four item GWAS on a standardised genetic scale',15,ink)
    key(69,750,'Overall liking (sum)',blue,'s')
    key(389,750,'Preference (difference)',green)
    fc=lambda v:273+512*v
    ticks(fc,[0,.2,.4,.6,.8,1],781,924,946)
    for y,label,i,j in [(823,'Coffee and tea*',e.loc['cross_drink_item_general_rg'],e.loc['cross_drink_item_preference_rg']),
                        (905,'With schooling',q.loc['common_general_liking_EA'],q.loc['common_preference_EA'])]:
        tx(56,y,label,14.8,ink,True)
        line(fc(i.estimate),y,fc(j.estimate),y,'#ABC1C4',2.6)
        for r,col,sym in [(i,blue,'s'),(j,green,'o')]:
            interval(fc,y,r,col,sym)
            tx(fc(r.estimate),y-26,num(r.estimate),14.7,col,True,'center')
    delta=q.loc['common_preference_minus_general_EA']
    tx(56,984,'Difference in correlations with schooling',14.2,ink,True)
    tx(805,984,num(delta.estimate)+'  ('+ci(delta)+')',14.2,green,True,'right')
    dr=e.loc[PAIRS[0]]
    tx(56,1018,'*Exploratory difference across drinks   '+num(dr.estimate)+'  ('+ci(dr)+')',13.2,muted)
    # D. Matched estimates from the component model
    heading(899,661,'D','Components of educational attainment')
    tx(899,704,'Genetic correlations with preference for the unsweetened version',14.5,ink)
    key(912,744,'Cog EA',blue,'s')
    key(1045,744,'NonCog EA',purple,'s')
    height=lambda v:918-311*v
    for t in [0,.2,.4]:
        yy=height(t)
        line(978,yy,1656,yy,muted if t==0 else rule,.9 if t==0 else .65)
        tx(955,yy,f'{t:g}',12.6,muted,align='right')
    for xx,lab,nm in [(1098,'Coffee','coffee'),(1324,'Tea','tea'),(1550,'Combined','common')]:
        tx(xx,943,lab,14.2,ink,True,'center')
        for xc,tag,col in [(xx-42,'Cog',blue),(xx+42,'NonCog',purple)]:
            r=q.loc[nm+'_'+tag]
            ax.add_patch(pat.Rectangle((xc-34,height(r.estimate)),68,918-height(r.estimate),ec='none',fc=col,zorder=2))
            low,high=height(r.lower),height(r.upper)
            line(xc,low,xc,high,navy,1.55,3)
            for h in [low,high]:line(xc-9,h,xc+9,h,navy,1.5,3)
            tx(xc,high-17,num(r.estimate),14,col,True,'center')
    delta=q.loc['common_NonCog_minus_Cog']
    tx(899,984,'Combined difference, NonCog EA minus Cog EA',14.2,ink,True)
    tx(1662,984,num(delta.estimate)+'  ('+ci(delta)+')',14.2,purple,True,'right')
    tx(899,1018,'Cog EA captures overlap with cognitive performance. NonCog EA is the residual component.',13.2,muted)
    # Review caption
    ax.add_patch(pat.Rectangle((0,1053),1720,127,fc=navy))
    contrast=q.loc['common_preference_minus_general_EA']
    if contrast.estimate>0 and contrast.p_holm_all<0.05:
        takeaway='The genetic link to education is stronger for preferring coffee and tea without sugar than for liking the drinks overall.'
    else:
        takeaway='Genetic correlations with education for relative preference and overall liking'
    tx(56,1096,takeaway,16.8,'white',True)
    tx(56,1142,'Whiskers and ranges show 95% confidence intervals. Genetic correlations cannot establish whether additional schooling changes taste.',13.9,'#D5E6EA')
    out=Path(out)
    out.mkdir(exist_ok=True,parents=True)
    for ext in ('pdf','png'):
        fig.savefig(out/(stem+'.'+ext),dpi=260,facecolor=fig.get_facecolor())
    plt.close(fig)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--dir-output',type=Path,help='FLT analysis root containing paper/main')
    parser.add_argument('--source',type=Path,help='Override the path to Source_Data.zip')
    parser.add_argument('--book',type=Path,help='Optional Supplementary_Tables.xlsx for D33 cross-checks')
    parser.add_argument('--out',type=Path,help='Separate destination, normally paper/review')
    args=parser.parse_args()
    root=args.dir_output or Path(os.environ.get('FLT_PROJECT',str(Path(os.environ.get('ANALYSIS_ROOT','/work/sph-huangj/analysis'))/'flt')))
    src=(args.source or root/'paper/main/Source_Data.zip').expanduser().resolve()
    if not src.is_file():parser.error('No source data at '+str(src))
    out=(args.out or (src.parent.parent/'review' if src.parent.name=='main' else src.parent/'review')).expanduser().resolve()
    if out==src.parent or src.parent in out.parents or out==root.resolve() or out==(root/'main').resolve():
        parser.error('Choose a separate review directory outside the input or upstream main directory')
    book=args.book or src.with_name('Supplementary_Tables.xlsx')
    if args.book and not book.is_file():parser.error('Missing workbook '+str(book))
    if not book.is_file():book=None
    def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
    inputs=[src]+([book] if book else [])
    hashes=[digest(p) for p in inputs]
    mf=src.with_name('FLT_manifest.json')
    if mf.is_file():
        entries=json.loads(mf.read_text())['files']
        for p,token in zip(inputs,hashes):
            if entries.get(p.name,{}).get('sha256')!=token:
                raise ValueError('Input digest differs from FLT_manifest.json for '+p.name)
    out.parent.mkdir(exist_ok=True,parents=True)
    with (out.parent/'.flt-highlights.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        with tempfile.TemporaryDirectory(dir=out.parent,prefix='.review-') as work:
            stage=Path(work)
            data=analyse(src,stage,book)
            draw(*data,stage,stem='FLT_D33_Graphical_Abstract')
            if [digest(p) for p in inputs]!=hashes:raise RuntimeError('Inputs changed during review')
            out.mkdir(exist_ok=True)
            names={p.name for p in stage.iterdir()}
            prior=names|{'D36_documented_sugar.csv'}
            backups=stage/'backup'
            backups.mkdir()
            added=[]
            try:
                for name in sorted(prior):
                    dest=out/name
                    if dest.is_symlink() or (dest.exists() and not dest.is_file()):
                        raise ValueError('Invalid review destination '+str(dest))
                    if dest.exists():dest.rename(backups/name)
                for name in sorted(names):
                    (stage/name).replace(out/name)
                    added.append(name)
            except BaseException:
                for name in added:(out/name).unlink(missing_ok=True)
                for path in backups.iterdir():path.rename(out/path.name)
                raise
            print('[COMPLETE]',out)

if __name__=='__main__':main()
