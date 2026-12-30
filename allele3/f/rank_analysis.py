"""Estimands for the allele-rank study. Inputs are sufficient statistics, never individual identifiers."""
from pathlib import Path
from collections import defaultdict
import numpy as np
import pandas as pd
from scipy.stats import t
from allele_measurement import stats_adjust_fdr

from turnover import OUTPUTS as TURNOVER_OUTPUTS
VERSION='turnover-20261220.FINAL'
OUTPUTS=[*TURNOVER_OUTPUTS,'same_site','same_blocks','age_capture_counts','age_magnitude','rank_effects','rank_blocks','rank_yield','anchor_curve','balance_effects','choice_transfer',
         'age_capture','age_pairs','age_sensitivity','age_pair_blocks','rank_robustness','erv1_sensitivity']
COHORTS=('gnomad','allofus')
CUTS=[0.,.0001,.001]
EDGES=[.01,.05,.10,.20,.30,.40,.50,.60,.70,.80,.90,.95,.99]
def write(root,name,rows):
    z=pd.DataFrame(rows)
    if z.empty:z=pd.DataFrame([{'status':'not_estimable','reason':'no eligible observations'}])
    z.to_csv(Path(root)/(name+'.tsv'),sep='\t',index=False,float_format='%.12g',na_rep='NA')

def jk(est,drops):
    v=np.asarray(drops,float)
    n=len(v)
    null=dict(se=None,ci_low=None,ci_high=None,p=None)
    if n<3 or not np.isfinite(v).all() or not np.isfinite(est):return null
    se=float(np.std(v)*np.sqrt(n-1))
    if not np.isfinite(se) or se<1e-14:return null
    delta=t.ppf(.975,n-1)*se
    return dict(se=se,ci_low=est-delta,ci_high=est+delta,p=float(2*t.sf(abs(est/se),n-1)))

def combine(blocks,keys):
    """Sum within-chromosome matched differences. Exact deletion removes all cells of one chromosome."""
    if not blocks:return []
    df=pd.DataFrame(blocks)
    res=[]
    for key,z in df.groupby(keys,sort=True,dropna=False):
        assert z.chrom.is_unique
        w=z.weight.sum()
        if w<=0:continue
        s=z.numerator.sum()
        e=s/w
        drops=(s-z.numerator)/(w-z.weight).replace(0,np.nan)
        mask=z.weight>0
        z=z[mask]
        a=dict(zip(keys,key if isinstance(key,tuple) else [key]))
        a.update(weight=int(w),chromosomes=len(z),cells=int(z.cells.sum()),estimate=e,
                 left=z.left_sum.sum()/w,right=z.right_sum.sum()/w,
                 max_weight_share=z.weight.max()/w,**jk(e,drops.loc[mask]))
        if 'log_gap' in z:a.update(mean_log2AF_gap=z.log_gap.sum()/w,
            mean_abs_log2AF_cell_gap=z.abs_log_gap.sum()/w)
        if 'events' in z:a.update(events_in_support=int(z.events.sum()))
        a['status']='estimated' if a['se'] is not None else 'descriptive_only'
        a['support_flag']='limited' if (len(z)<10 or w<100 or a['max_weight_share']>.25 or a.get('events_in_support',100)<20) else 'standard'
        a['q']=None
        res.append(a)
    stats_adjust_fdr(res)
    return res

def block(kw,weights,left,right,log_gap=None,events=None):
    w=np.asarray(weights,float)
    if not w.size or w.sum()==0:return None
    a=dict(kw,weight=int(w.sum()),cells=int((w>0).sum()),
           numerator=w@(left-right),left_sum=w@left,right_sum=w@right)
    if log_gap is not None:
        a.update(log_gap=w@log_gap,abs_log_gap=w@np.abs(log_gap))
    if events is not None:a.update(events=int(np.asarray(events).sum()))
    return a

def rank_blocks(raw):
    """Three-way overlap inside each chromosome, context, focal base and frequency cell.

    A=sole ALT, B=leading ALT at a two-ALT position, C=second ALT at a two-ALT position.
    Same weights for all three contrasts. The two-position rank comparison also
    uses its maximal pairwise support. K=3 never enters a K=2 contrast.
    """
    if raw.empty:return []
    out=[]
    for (ch,c,shared),x in raw.groupby(['chrom','cohort','shared_order']):
        if not x.context.str.fullmatch('[ACGT]{3}').all():raise ValueError('Invalid trinucleotide')
        cpg=(x.context.str.slice(1)=='CG')|(x.context.str.slice(0,2)=='CG')
        for variant,u in [('all',x),('no_CpG',x[~cpg]),('AF_ge_1over1024',x[x.band>=-40])]:
            if shared and variant!='all':continue
            # floor(4 log2 AF) >= -40 corresponds to AF >= 1/1024.
            if u.empty:continue
            idx=['context','alt','band']
            vals=['n','sum_score','high','sum_log2af','sum_unused','splice_n','sum_splice','other_n','seen']
            matrices={(int(k),int(r)):v.set_index(idx)[vals] for (k,r),v in u.groupby(['k','rank'])}
            def match(design,labels,pairs):
                if any(a not in matrices for a in labels):return
                s=pd.concat([matrices[a] for a in labels],axis=1,join='inner',keys=range(len(labels)))
                if s.empty:return
                ns=np.stack([s[i].n.to_numpy() for i in range(len(labels))])
                n_min=ns.min(axis=0)
                base=dict(chrom=ch,cohort=c,variant='shared_order' if shared else variant,design=design)
                for il,ir,label in pairs:
                    l=s[il];r=s[ir]
                    gap=l.sum_log2af/l.n-r.sum_log2af/r.n
                    def add(measure,left,right,w=n_min,lg=gap):
                        record=block(dict(base,contrast=label,measure=measure),w,np.asarray(left),np.asarray(right),
                                     np.asarray(lg) if lg is not None else None)
                        if record is not None:out.append(record)
                    add('PHRED',l.sum_score/l.n,r.sum_score/r.n)
                    add('PHRED_ge10_pp',100*l.high/l.n,100*r.high/r.n)
                    if design=='k2':
                        add('unused_PHRED',l.sum_unused/l.n,r.sum_unused/r.n)
                        add('PHRED_minus_unused',(l.sum_score-l.sum_unused)/l.n,(r.sum_score-r.sum_unused)/r.n)
                        for metric,col,den,factor in [('splice_abs','sum_splice','splice_n',1.),('other_report_pp','seen','other_n',100.)]:
                            if shared and metric=='other_report_pp':continue
                            ok=(l[den]>0)&(r[den]>0)
                            if ok.any():
                                L,R=l[ok],r[ok]
                                add(metric,factor*L[col]/L[den],factor*R[col]/R[den],np.minimum(L[den],R[den]),None)
            match('three_arm',[(1,1),(2,1),(2,2)],[(2,0,'total'),(1,0,'site'),(2,1,'rank')])
            match('k2',[(2,1),(2,2)],[(1,0,'ALT2_minus_ALT1')])
            match('k3',[(3,1),(3,2),(3,3)],[(2,0,'ALT3_minus_ALT1'),(1,0,'ALT2_minus_ALT1'),(2,1,'ALT3_minus_ALT2')])
    return out

def check_identities(res):
    q=pd.DataFrame(res)
    if q.empty:return
    for _,z in q[q.design.eq('three_arm')].groupby(['cohort','variant','measure']):
        b=z.set_index('contrast').estimate
        if len(b)!=3 or z.weight.nunique()!=1 or abs(b.total-b['rank']-b.site)>1e-8:
            raise ValueError('Non-additive matched decomposition')
    for _,z in q[q.design.eq('k2')].groupby(['cohort','variant']):
        b=z.set_index('measure').estimate
        if abs(b.PHRED-b.unused_PHRED-b.PHRED_minus_unused)>1e-8:
            raise ValueError('Unused candidate score check failed')

def yield_table(af):
    rows=[]
    for (c,r),z in af[af.scope.eq('autosomes')].groupby(['cohort','rank']):
        for afmin in [0.,1e-5,1e-4,1e-3,.01]:
            x=z[(z.lower>=afmin)&(z.scored>0)]
            if x.empty:continue
            n=int(x.scored.sum())
            high=int(np.rint(x.high_fraction*x.scored).sum())
            rows.append(dict(cohort=c,rank=r,minimum_AF=afmin,scored=n,PHRED_ge10=high,
                         above_percent=100*high/n,mean_PHRED=np.average(x.mean_PHRED,weights=x.scored)))
    return rows

def anchor_blocks(a):
    # No imputation of REF from split rows. This is an ALT-AF analysis, not a MAF analysis.
    rows=[]
    windows={'balanced':[5,6],'low':[0],'left':[4],'right':[7],'high':[11]}
    for (ch,c,cut),v in a.groupby(['chrom','source','cutoff']):
        parts={k:v[v.band.isin(b)].groupby(['context','anchor'])[['total','any_extra','both']].sum() for k,b in windows.items()}
        for ref in ['low','left','right','high']:
            z=parts['balanced'].join(parts[ref],how='inner',lsuffix='_l',rsuffix='_r')
            if z.empty:continue
            for end in ['any_extra','both']:
                q=block(dict(chrom=ch,source=c,cutoff=cut,comparison='balanced_vs_'+ref,measure=end+'_per_100k'),
                   np.minimum(z.total_l,z.total_r),1e5*z[end+'_l']/z.total_l,1e5*z[end+'_r']/z.total_r,
                   events=z[end+'_l']+z[end+'_r'])
                if q is not None:rows.append(q)
        # Same support for BOTH local comparisons. Positive slopes against
        # both adjacent flanks are needed for a local maximum.
        z=pd.concat([parts[k] for k in ('balanced','left','right')],axis=1,join='inner',keys=['mid','lo','hi'])
        if not z.empty:
            w=z.xs('total',axis=1,level=1).min(axis=1)
            for end in ['any_extra','both']:
                for ref in ['lo','hi']:
                    q=block(dict(chrom=ch,source=c,cutoff=cut,comparison='peak_vs_'+ref,measure=end+'_per_100k'),
                        w,1e5*z['mid'][end]/z['mid'].total,1e5*z[ref][end]/z[ref].total,
                        events=z['mid'][end]+z[ref][end])
                    if q is not None:rows.append(q)
    return rows

def calibration(z,minimum=20):
    """Cross-fit candidate probabilities. Refit on every outer chromosome deletion.

    diff = sum(similarity_A - similarity_B). selected = sum(observed - competitor).
    Null expectation for the latter is (2*p_A - 1) * diff. Unsupported cells excluded.
    """
    if z.empty:return None
    key=['band','context','anchor']
    ext=z.groupby(key)[['one','pick']].transform('sum')-z[['one','pick']]
    ok=(ext.one>=minimum)&(ext.pick>0)&(ext.pick<ext.one)
    z=z[ok];ext=ext[ok];n=z.one.sum()
    if not n:return None
    direct=z.selected.sum()/n
    expected=((2*ext.pick/ext.one-1)*z['diff']).sum()/n
    return dict(n=int(n),direct=direct,expected=expected,estimate=direct-expected,
                supported_chromosomes=z.chrom.nunique(),cells=len(z))
def choice_transfer(a):
    rows=[]
    for (source,cut),v in a[a.one>0].groupby(['source','cutoff']):
        z=v.reset_index(drop=True)
        fit=calibration(z)
        if not fit:continue
        delete=[calibration(z[z.chrom!=c]) for c in z.chrom.unique()]
        err=jk(fit['estimate'],[f['estimate'] if f else np.nan for f in delete])
        if fit['supported_chromosomes']<3:err=jk(fit['estimate'],[])
        rows.append(dict(source=source,cutoff=cut,one_extra=int(z.one.sum()),**fit,**err,q=None,
                         status='estimated' if err['se'] is not None else 'descriptive_only'))
    stats_adjust_fdr(rows)
    return rows

def paired_blocks(df):
    """Balance which base is ALT1 before pooling ALT2 minus ALT1 within sites.

    Estimate = sum w * (mean(delta | order 0) + mean(delta | order 1)) / (2 * sum w).
    An additive base-specific score contrast cancels if constant within a matched cell.
    """
    rows=[]
    keys=['band','context','bases']
    for (chrom,cohort,band),z in df.groupby(['chrom','cohort','ratio_bin']):
        for variant,sub in [('all',z),('AF_ge_1over1024',z[z.band>=-40])]:
            a,b=[sub[sub.order_idx==i].set_index(keys) for i in [0,1]]
            v=a.join(b,how='inner',lsuffix='_a',rsuffix='_b')
            for metric,col,den,mul in [('PHRED','delta','n',1.),('PHRED_ge10_pp','high','n',100.),
                                       ('splice_abs','splice','both_splice',1.)]:
                u=v[(v[den+'_a']>0)&(v[den+'_b']>0)]
                if u.empty:continue
                m=np.minimum(u[den+'_a'],u[den+'_b'])
                la=mul*u[col+'_a']/u[den+'_a'];lb=mul*u[col+'_b']/u[den+'_b']
                rows.append(dict(chrom=chrom,cohort=cohort,ratio_bin='0.8_to_1' if band else '0.5_to_0.8',
                    variant=variant,measure=metric,weight=2*int(m.sum()),cells=len(m),
                    contributing_sites=int((u[den+'_a']+u[den+'_b']).sum()),numerator=m@(la+lb),
                    left_sum=2*(m@la),right_sum=2*(m@lb)))
    return rows

def within_summary(blocks):
    keys=['cohort','ratio_bin','variant','measure']
    out=combine(blocks,keys)
    if not out:return out
    n=pd.DataFrame(blocks).groupby(keys).contributing_sites.sum().to_dict()
    for a in out:
        a['contributing_sites']=int(n[tuple(a[k] for k in keys)])
        a['delta_order_0']=a.pop('left');a['delta_order_1']=a.pop('right')
        if abs(a['estimate']-.5*(a['delta_order_0']+a['delta_order_1']))>1e-8:
            raise ValueError('Order-balanced site contrast failed')
    return out

def modern(paths,stage):
    blocks=[];anchors=[];paired=[]
    for p in paths:
        if p.name in ('chrX','chrY'):continue
        r=pd.read_table(p/'rank_cells.tsv')
        if not r.empty:blocks.extend(rank_blocks(r))
        paired.extend(paired_blocks(pd.read_table(p/'same_cells.tsv')))
        a=pd.read_table(p/'anchor_cells.tsv')
        if not a.empty:anchors.append(a)
    res=combine(blocks,['cohort','variant','design','contrast','measure'])
    check_identities(res)
    write(stage,'same_site',within_summary(paired));write(stage,'same_blocks',paired)
    write(stage,'rank_blocks',blocks);write(stage,'rank_effects',res)
    write(stage,'rank_yield',yield_table(pd.read_table(stage/'af_avi.tsv')))
    profile=[];balance=[];trans=[]
    if anchors:
        a=pd.concat(anchors,ignore_index=True)
        if not (a.one+a.both==a.any_extra).all():raise ValueError('Anchor counts do not reconcile')
        profile=a.groupby(['source','cutoff','band'])[['total','any_extra','one','both']].sum().reset_index()
        profile['lower']=profile.band.map(lambda i:EDGES[i])
        profile['upper']=profile.band.map(lambda i:EDGES[i+1])
        profile['per_100k']=1e5*profile.any_extra/profile.total
        balance=combine(anchor_blocks(a),['source','cutoff','comparison','measure'])
        trans=choice_transfer(a)
    write(stage,'anchor_curve',profile);write(stage,'balance_effects',balance);write(stage,'choice_transfer',trans)

class Capture:
    """Use every sampled nucleotide as an ascertainment opportunity.
    A 0 here is a failure to measure, never an ancient allele frequency.
    """
    def __init__(self):
        self.cells=defaultdict(lambda:[0,0,0])
        self.pairs=defaultdict(lambda:[0,0,0,0])
    def add(self,notes,contexts):
        bysite={}
        for a in notes:
            r={'primary':1,'secondary':2,'additional':3}.get(a['role'])
            if not r:continue
            sid=a['site_id'];k=int(a['locus_n_alt_ac5'])
            ctx=contexts[sid];ch=str(a['chrom'])
            af=a['modern_af']
            good=int(a['panel_status']=='assayed_pass')
            if k>1:
                bysite.setdefault((ch,k,sid),{})[r]=good
                key=(ch,k,r,int(np.floor(4*np.log2(af))),ctx,a['ref']+a['allele'])
                v=self.cells[key];v[0]+=1;v[1]+=good;v[2]+=np.log2(af)
        for (ch,k,sid),v in bysite.items():
            if len(v)!=k:raise ValueError('Incomplete rank set at '+sid)
            for r in range(2,k+1):
                self.pairs[(ch,k,r)][2*v[1]+v[r]]+=1
    def finish(self,stage):
        matched=[];raw=[]
        for (ch,k,r),(neither,later,first,both) in sorted(self.pairs.items()):
            raw.append(dict(chrom=ch,k=k,rank=r,targets=neither+later+first+both,
                only_ALT1=first,only_later=later,both=both,neither=neither))
        write(stage,'age_capture_counts',raw)
        if not self.cells:
            write(stage,'age_capture',[]);return
        v=pd.DataFrame([(*key,*val) for key,val in self.cells.items()],
                   columns=['chrom','k','rank','band','context','sub','n','measured','sumlog'])
        for (ch,k),x in v.groupby(['chrom','k']):
            for label,keys in [('AF_sub',['band','sub']),('AF_tri',['band','sub','context'])]:
                u=x if label=='AF_sub' else x[x.context.str.fullmatch('[ACGT]{3}')]
                counts={i:j.groupby(keys)[['n','measured','sumlog']].sum() for i,j in u.groupby('rank')}
                if 1 not in counts:continue
                for r in range(2,int(k)+1):
                    if r not in counts:continue
                    z=counts[r].join(counts[1],how='inner',lsuffix='_l',rsuffix='_f')
                    rec=block(dict(chrom=ch,k=k,rank=r,match=label),np.minimum(z.n_l,z.n_f),
                              100*z.measured_l/z.n_l,100*z.measured_f/z.n_f,
                              z.sumlog_l/z.n_l-z.sumlog_f/z.n_f,z.measured_l+z.measured_f)
                    if rec: matched.append(rec)
        write(stage,'age_capture',combine(matched,['k','rank','match']))

def split_operators(ss,coords,repeats=8):
    """Build two disjoint adjusted linear slope operators for each balanced split.
    Operators are used in memory only. Never serialize membership, identifiers or dosages.
    """
    from allele_measurement import stats_linear_model
    n=len(ss)
    cells=defaultdict(list)
    for i,s in enumerate(ss):cells[(s['region'],s['time_bin'],s['measurement_source'])].append(i)
    rng=np.random.default_rng(17122026)
    weights=[];quality=[]
    for _ in range(repeats):
        partitions=[[],[]]
        for key in sorted(cells):
            ix=rng.permutation(cells[key]);offset=int(rng.integers(2))
            for j in (0,1):partitions[j].extend(ix[(offset+j)%2::2])
        pair=np.zeros((2,n),float);nfit=[]
        for j,ids in enumerate(partitions):
            ids=np.sort(np.asarray(ids,dtype=int))
            if not len(ids):break
            out=np.zeros(len(ids))
            fit=stats_linear_model([ss[i] for i in ids],rng.standard_normal(len(ids)),pcs=coords,
                                   slope_operator=out)
            if fit['status']!='estimated':break
            pair[j,ids]=out;nfit.append(fit['n'])
        if len(nfit)==2:
            if np.any((pair[0]!=0)&(pair[1]!=0)):raise ValueError('Overlapping split samples')
            weights.append(pair);quality.append(nfit)
    return np.array(weights),quality

def distributed_change(matrix,sets,ss,coords,stage):
    """Cross-product of independent half-sample slopes, averaged over splits and loci.
    Avoids squaring one noisy estimate. Nonpositive estimates are possible.
    """
    eligible=sorted({z for pairs in sets.values() for i,j,c in pairs for z in (i,j)})
    if not eligible:
        write(stage,'age_magnitude',[]);return
    w,sizes=split_operators(ss,coords)
    if len(w)<2:
        write(stage,'age_magnitude',[dict(status='not_estimable',reason='fewer than two valid splits',valid_splits=len(w))])
        return
    values={}
    for start in range(0,len(eligible),192):
        ix=eligible[start:start+192]
        m=np.stack([matrix[i] for i in ix]).astype(float)
        b=(m@w.reshape(-1,len(ss)).T).reshape(len(ix),len(w),2)*100
        values.update(zip(ix,b[:,:,0]*b[:,:,1]))
    out=[]
    for name,pairs in sets.items():
        if not pairs:continue
        u=np.array([values[l] for l,r,ch in pairs]);v=np.array([values[r] for l,r,ch in pairs])
        ch=np.array([ch for l,r,ch in pairs]);uniq=np.unique(ch)
        diff=u-v;est=diff.mean()
        drops=[diff[ch!=c].mean() for c in uniq] if len(uniq)>1 else []
        err=jk(est,drops)
        out.append(dict(design=name,pairs=len(pairs),chromosomes=len(uniq),valid_splits=len(w),
           min_people_per_half=int(np.min(sizes)),later_crossproduct=u.mean(),first_crossproduct=v.mean(),
           estimate=est,split_min=diff.mean(axis=0).min(),split_max=diff.mean(axis=0).max(),
           status='estimated' if err['se'] is not None else 'descriptive_only',
           unit='squared_percentage_points_per_millennium_squared',q=None,**err))
    stats_adjust_fdr(out);write(stage,'age_magnitude',out)

def temporal(stage,ss,coords,names,matrix,extras):
    """Follow the same nucleotide. Pair only different positions of equal multiplicity."""
    from allele_measurement import stats_linear_model
    designs=defaultdict(lambda:defaultdict(lambda:defaultdict(list)))
    for i,(r,ch,agree,k,af) in enumerate(names):
        if k<2:continue
        sub,tri,sid=extras[i]
        joint=(ch,sub,int(np.floor(4*np.log2(af))))
        specs=[('AF_sub',joint)]
        if agree:specs.append(('shared_order',joint))
        if len(tri)==3 and set(tri)<=set('ACGT'):specs.append(('AF_tri',(*joint,tri)))
        for design,key in specs:
            for goal in range(2,k+1):
                if r in (1,goal):
                    designs[f'k{k}_ALT{goal}_{design}'][key][r].append(i)
    sets={}
    for name,d in designs.items():
        pairs=[]
        for key,b in sorted(d.items()):
            if len(b)!=2:continue
            first,later=sorted(b)
            x,y=[sorted(b[r],key=lambda i:(names[i][4],extras[i][2])) for r in (later,first)]
            n=min(len(x),len(y))
            for j in range(n):
                l=x[int((j+.5)*len(x)/n)];r=y[int((j+.5)*len(y)/n)]
                if extras[l][2]==extras[r][2]:raise ValueError('Focal substitution is not unique')
                pairs.append((l,r,key[0]))
        if pairs:sets[name]=pairs
    def fit(ind,response):
        f=stats_linear_model([ss[i] for i in ind],response[ind],pcs=coords)
        f.pop('included_sample_ids',None)
        return f
    rows=[];sens=[];blocks=[]
    regions=sorted({s['region'] for s in ss});allidx=np.arange(len(ss))
    for name,pairs in sorted(sets.items()):
        n=len(pairs);bych=defaultdict(lambda:np.zeros((2,len(ss)),float));den=defaultdict(int)
        for l,r,ch in pairs:
            bych[ch][0]+=matrix[l];bych[ch][1]+=matrix[r];den[ch]+=1
        total=sum(bych.values())
        diff=total[0]-total[1]
        base=dict(design=name,pairs=n,chromosomes=len(bych),max_weight_share=max(den.values())/n,
                  AF_later=np.mean([names[l][4] for l,r,ch in pairs]),AF_first=np.mean([names[r][4] for l,r,ch in pairs]),
                  mean_abs_log2AF_gap=np.mean([abs(np.log2(names[l][4]/names[r][4])) for l,r,ch in pairs]))
        outs=[]
        for arm,y in zip(['later','first','difference'],[total[0],total[1],diff]):
            f=fit(allidx,y/n);outs.append(dict(base,arm=arm,**f))
        if all(z['status']=='estimated' for z in outs):
            if len({z['n'] for z in outs})!=1 or abs(outs[0]['estimate']-outs[1]['estimate']-outs[2]['estimate'])>1e-10:
                raise ValueError('Matched ancient arms do not reconcile')
        drops=[]
        for ch,a in sorted(bych.items()):
            if den[ch]==n:continue
            f=fit(allidx,(diff-a[0]+a[1])/(n-den[ch]))
            blocks.append(dict(design=name,omitted_chromosome=ch,pairs_retained=n-den[ch],
                               estimate=f['estimate'],status=f['status']))
            drops.append(f['estimate'] if f['status']=='estimated' else np.nan)
        z=outs[-1]
        if z['status']=='estimated':
            z.update({'chr_'+k:v for k,v in jk(z['estimate'],drops).items()})
        rows.extend(outs)
        conditions=[('last_'+str(age),[i for i,s in enumerate(ss) if s['age_bp']<=age]) for age in (8000,6000)]
        if len(regions)>1:conditions.extend(('omit_'+reg,[i for i,s in enumerate(ss) if s['region']!=reg]) for reg in regions)
        for status,ix in conditions:
            if not ix:continue
            z=fit(np.array(ix,dtype=int),diff/n)
            sens.append(dict(design=name,pairs=n,restriction=status,**z))
    stats_adjust_fdr([r for r in rows if r['arm']=='difference'])
    write(stage,'age_pairs',rows);write(stage,'age_sensitivity',sens);write(stage,'age_pair_blocks',blocks)
    distributed_change(matrix,sets,ss,coords,stage)

def sensitivity_checks(stage):
    if (stage/'age_models.tsv').is_file():
        z=pd.read_table(stage/'age_models.tsv')
        for r in [2,3]:
            b=z[z.contrast.isin([f'ALT{r}_multi',f'ALT{r}_all'])]
            if len(b)==2 and b[['estimate','p','loci','n']].drop_duplicates().shape[0]!=1:raise ValueError('Rank redundancy check failed')
        z=z[~z.contrast.isin(['ALT2_multi','ALT3_multi'])].copy()
        u=z[['contrast','loci','n','estimate','p','q']].rename(columns={'q':'q_all_rows'}).to_dict('records')
        stats_adjust_fdr(u)
        write(stage,'rank_robustness',u)
    if (stage/'erv1_arms.tsv').is_file():
        z=pd.read_table(stage/'erv1_arms.tsv')
        d=[]
        for age,u in z.groupby('max_age'):
            if len(u)!=3 or set(u.status)!={'estimated'}:continue
            w=u.set_index('contrast')
            a,b,c=[w.loc[i] for i in ['case_mean','control_mean','paired_difference']]
            if a.n!=b.n or a.n!=c.n or abs(a.estimate-b.estimate-c.estimate)>1e-9:raise ValueError('ERV1 component mismatch')
            d.append(dict(years=age,n=a.n,sets=a.loci,target_pp=100*a.estimate,control_pp=100*b.estimate,
                          difference_pp=100*c.estimate,low_pp=100*c.ci_low,high_pp=100*c.ci_high))
        write(stage,'erv1_sensitivity',d)
