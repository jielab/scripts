"""Audit and trace fixed nucleotides at the same genomic positions over five panels."""
from pathlib import Path
import numpy as np
import pandas as pd

periods=['oldest','early','middle','recent','modern']
ages=['8–10','5–8','2–5','0–2','Today']
roles=['REF*','ALT1','ALT2']
keys=['chrom','pos','ref','ALT1','ALT2']
pairs=[(0,1),(0,2),(1,2)]
def verify(condition,msg):
    if not condition: raise ValueError(msg)

def compute(src,dst=None):
    def read(name): return pd.read_csv(Path(src)/(name+'.csv'))
    t=read('TimePairCounts')
    w=read('TimeFrequencies')
    raw=read('FigS3_All')
    verify(not t.duplicated(keys[:2]).any() and len(t)>0,'Position must be unique')
    for r,a,b in t[keys[2:]].values:
        verify(len({r,a,b})==3 and {r,a,b}<=set('ACGT'),'Inconsistent bases')
    paired=t.merge(raw,on=keys,validate='1:1',how='left')
    verify(paired.coding.eq('split_ALT_records').all() and (paired.AF1>paired.AF2).all(),'Unexpected allele definitions')
    k2=read('Fig4_CarrierBasis').query("k==2 and rank==2 and support=='same_rank'").rename(columns={'base':'ALT2'})
    verify(len(t.merge(k2,on=['chrom','pos','ref','ALT2'],validate='1:1'))==len(t),'Incompatible K2 panel')
    check=read('Reich_PairAudit')
    verify(t.merge(check,on=keys,how='left',validate='1:1').status.eq('verified').all(),'Unverified site')
    verify(t.merge(read('Fig4_ALT3'),on=keys[:2]).empty,'ALT3 overlaps pairs. Reassess the complete count model.')
    def cols(s):return t[[p+s for p in periods]].to_numpy()
    n=read('Fig4_Epochs').set_index('scope').loc[periods,'n'].to_numpy(dtype=int)
    an=cols('_AN')
    verify((an==2*n).all(),'Incorrect denominator')
    a,b=cols('_ALT1_AC'),cols('_ALT2_AC')
    # The remainder contains REF and any allele omitted by the split calls.
    # There is no ALT3 measurement in the paired K2 table.
    x=np.stack([an-a-b,a,b],axis=2)
    verify((x>=0).all() and (x==np.rint(x)).all() and (x.sum(2)==an).all(),'Count closure failed')
    x=x.astype(int)
    f=100*x/an[:,:,None]
    np.testing.assert_allclose(f.sum(2),100,rtol=0,atol=2e-12)
    np.testing.assert_allclose(f[:,:,2]-f[:,:,1],paired[[p+'_unadjusted_pp' for p in periods[:4]]+['modern_gap_pp']].to_numpy(),rtol=0,atol=1e-6)
    for j in (1,2):
        key=keys[:2]+[roles[j]]
        part=w[w.role==roles[j]].rename(columns={'base':roles[j]})
        v=t.merge(part,on=key,validate='1:1',how='left')
        np.testing.assert_allclose(v[[p+'_pct' for p in periods]].to_numpy(),f[:,:,j],rtol=0,atol=1e-6)
    # 0-based competition ranks. Counts equal to one another occupy the same rank.
    rank=(x[:,:,:,None]<x[:,:,None,:]).sum(-1)
    gap=np.stack([x[:,:,i]-x[:,:,j] for i,j in pairs],axis=2)
    unique=(gap!=0).all((1,2))
    changed=(rank[:,1:]!=rank[:,:-1]).any(2)
    zoom=unique & changed.any(1)
    groups={'all':np.ones(len(t),bool),'strict':unique,'switch':zoom}
    tests=[]
    for pp in (0,1,2,5):
        hi=gap*100>pp*an[:,:,None]
        lo=gap*100< -pp*an[:,:,None]
        down=hi[:,:-1]&lo[:,1:]
        up=lo[:,:-1]&hi[:,1:]
        cross=up|down
        both=hi.any(1)&lo.any(1)
        if pp==0:
            verify(np.array_equal(cross[unique].any(2),changed[unique]),'Inconsistent strict switches')
            direct=cross.any(2)
            altboth=both[:,2]
        if pp==2:groups['margin2']=unique & cross.any((1,2))
        for label,mask in list(groups.items())[:3]:
            for p in range(4):
                tag=roles[pairs[p][0]]+' vs '+roles[pairs[p][1]] if p<3 else 'any pair'
                c=cross[mask,:,p] if p<3 else cross[mask].any(2)
                e=both[mask,p] if p<3 else both[mask].any(1)
                for i in range(5):
                    tests.append(dict(panel=label,sites=mask.sum(),margin_gt_pp=pp,pair=tag,
                      start=periods[i] if i<4 else 'any adjacent',end=periods[i+1] if i<4 else 'deduplicated',
                      positions_reversed=int(c[:,i].sum() if i<4 else c.any(1).sum()),
                      first_to_second=int(down[mask,i,p].sum()) if i<4 and p<3 else None,
                      second_to_first=int(up[mask,i,p].sum()) if i<4 and p<3 else None,
                      both_orders_any_period=int(e.sum()) if i==4 else None))
    out=t[keys].copy()
    out['unique_all_five']=unique
    out['strict_switch_panel']=zoom
    out['switch_margin2_panel']=groups['margin2']
    out['ALT_both_led']=altboth
    out['any_adjacent_strict_reversal']=direct.any(1)
    out['episode_count_strict_panel']=np.where(unique,changed.sum(1),np.nan)
    out['return_to_initial_order']=zoom & (rank[:,0]==rank[:,-1]).all(1)
    out['unchanged_leader_among_switches']=zoom & (rank.argmin(2)==rank[:,0].argmin(1)[:,None]).all(1)
    for i,p in enumerate(periods):
        out[p+'_AN']=an[:,i]
        for k,y in enumerate(['REFstar','ALT1','ALT2']):
            out[p+'_'+y+'_AC']=x[:,i,k]
            out[p+'_'+y+'_pct']=f[:,i,k]
            out[p+'_'+y+'_rank']=rank[:,i,k]+1
    links=[];summary=[];diagrams={}
    for name,mask in groups.items():
        rows=rank[mask]
        # nodes[time, rank, identity], edges[interval, identity, source rank, target rank]
        nodes=np.array([[np.bincount(rows[:,i,k],minlength=3) for k in range(3)] for i in range(5)]).transpose(0,2,1)
        edges=np.array([[np.bincount(rows[:,i,k]*3+rows[:,i+1,k],minlength=9).reshape(3,3) for k in range(3)] for i in range(4)])
        np.testing.assert_array_equal(edges.sum(3).transpose(0,2,1),nodes[:-1])
        np.testing.assert_array_equal(edges.sum(2).transpose(0,2,1),nodes[1:])
        verify((nodes.sum(1)==mask.sum()).all(),'Lost site or identity')
        for i,p in enumerate(periods):
            q=dict(panel=name,period=p,people=n[i],sites=int(mask.sum()),
                mean_REFstar_pct=f[mask,i,0].mean(),mean_ALT1_pct=f[mask,i,1].mean(),mean_ALT2_pct=f[mask,i,2].mean(),
                sites_equal=(gap[mask,i]==0).any(1).sum(),any_pair_reverses_to_next=direct[mask,i].sum() if i<4 else None)
            summary.append(q)
            if i==4:continue
            for k,r,u in np.ndindex((3,3,3)):
                links.append(dict(panel=name,start=p,end=periods[i+1],identity=roles[k],rank_from=r+1,rank_to=u+1,
                                  sites=int(edges[i,k,r,u])))
        diagrams[name]=(nodes,edges)
    if dst:
        dest=Path(dst);dest.mkdir(parents=True,exist_ok=True)
        for name,data in [('SankeySites',out),('SankeyFlows',links),('SankeySummary',summary),('SankeyReversals',tests)]:
            pd.DataFrame(data).to_csv(dest/(name+'.csv'),index=False,float_format='%.12g')
    return dict(t=t,x=x,f=f,n=n,rank=rank,groups=groups,graphs=diagrams,sites=out,summary=pd.DataFrame(summary),stats=pd.DataFrame(tests))

# Shared geometry for print and the offline interactive viewer.
col=['#078478','#2662B2','#E35822']
pale=['#B4DFD6','#BFD6F2','#F8CEB3']
def layout(diag,x,y,width,height,bh,gap,lean,inner):
    counts,edges=diag
    unit=(width-2*gap-lean-6*inner)/counts[0].sum()
    nodes={};block=[]
    for i in range(5):
        left=x+lean*i/4
        yy=y+i*height/4
        for r in range(3):
            begin=left
            for k in range(3):
                w=unit*counts[i,r,k]
                nodes[i,r,k]=(left,yy,w,int(counts[i,r,k]))
                left+=w+inner
            left-=inner
            block.append((i,r,begin,left))
            left+=gap
    flows=[]
    for (i,k,r,u),n in np.ndenumerate(edges):
        if n==0:continue
        a,b,_,_=nodes[i,r,k];c,d,_,_=nodes[i+1,u,k]
        a+=unit*edges[i,k,r,:u].sum()
        c+=unit*edges[i,k,:r,u].sum()
        flows.append((i,k,r,u,a,b+bh/2,c,d-bh/2,n*unit,int(n)))
    flows.sort(key=lambda v:(v[2]!=v[3],-v[-1]))
    return nodes,flows,block

def explorer(g,src,dest):
    import json
    def enc(obj):return json.dumps(obj,ensure_ascii=False,separators=(',',':'),default=lambda x:x.item())
    db={}
    for name,diagram in g['graphs'].items():
        ns,ls,B=layout(diagram,77,65,793,470,23,39,116,0.55)
        db[name]=dict(nodes=[[*key,*value] for key,value in ns.items() if value[3]],links=ls,
           headings=[[(a+b)/2,r] for i,r,a,b in B if i==0],ids=np.flatnonzero(g['groups'][name]).tolist(),
           events=g['summary'].query('panel==@name').iloc[:4,-1].astype(int).tolist())
    check=pd.read_csv(Path(src)/'Reich_PairAudit.csv')
    info=g['t'].merge(check,on=keys,how='left',validate='1:1')
    ids=info.rsid1.where(info.rsid1==info.rsid2,'').fillna('')
    payload=dict(db=db,rows=[(str(row.chrom)+':'+str(row.pos),ids.iloc[i],row.ref+row.ALT1+row.ALT2,
      g['x'][i].tolist(), g['rank'][i].tolist()) for i,row in g['t'].iterrows()],people=g['n'].tolist(),
      colors=col,pale=pale,means={q:part.iloc[:,4:7].to_numpy().round(5).tolist() for q,part in g['summary'].groupby('panel')})
    html=Path(__file__).with_name('viewer.html').read_text(encoding='utf-8')
    Path(dest).write_text(html.replace('@@DATA@@',enc(payload).replace('</','<\\/')),encoding='utf-8')

if __name__=='__main__':
    import argparse
    home=Path(__file__).resolve().parents[1]
    parser=argparse.ArgumentParser(description='Draw the matched-site rank Sankey and export its underlying counts.')
    parser.add_argument('source',nargs='?',type=Path,default=home/'Source_Data')
    parser.add_argument('--out',type=Path,default=home/'Sankey')
    args=parser.parse_args()
    import figures
    # Standalone option requires only the upstream CSVs.
    figures.draw(args.source,args.out,args.out,only=['Sankey'])
