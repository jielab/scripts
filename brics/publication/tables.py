"""Generate the exact twelve displayed tables and their full-precision sources."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from openpyxl.styles import Font,PatternFill,Alignment
from openpyxl.utils import get_column_letter
from graphic import TRAITS,report,read
from decomposition import decompose
import prsformer_summary
TITLES=['Global and regional models fitted to the same variant weights',
'Participants and genomic coverage','Concentration of regional score variance',
'Leading blocks by absolute standardized correction','Contiguous maps with matched variant counts',
'Prediction after removing or retaining high-variance blocks','Performance and calibration of single-source models',
'Multichannel prediction and pairwise comparisons','Decomposition of predictive R² within reference groups',
'Identifying large individual errors','Training exclusions and matched residual prediction','Agreement in the upper tail of predictions across contiguous maps']
def tables(root,out,draft=False):
    src=out/'source_data';src.mkdir(exist_ok=True,parents=True)
    tb=out/'tables';tb.mkdir(exist_ok=True,parents=True)
    tbl=[[] for _ in TITLES]
    def save(n,cs,*xs):tbl[n].append(dict(zip(cs.split('|'),xs,strict=True)))
    def ci(x,l,h,k=5):
        return f'{x:+.{k}f} ({l:+.{k}f}, {h:+.{k}f})' if pd.notna(l) else 'Unavailable'
    def series(t,i,s):return read(root,t,i,s).assign(trait=t)
    def control(t,file):return pd.read_csv(report(root,t,file+'.tsv'),sep='\t')
    perf=pd.concat([series(t,i,s) for t in TRAITS for i,s in [(2,'performance'),(3,'performance'),(3,'other_performance')]],ignore_index=True).drop_duplicates(['trait','ancestry','method'])
    pf=prsformer_summary.aggregate(root,TRAITS,src,perf)
    if not pf["prsformer_performance"].empty:
        perf=pd.concat([perf,pf["prsformer_performance"]],ignore_index=True)
    perf.to_csv(src/'model_performance.csv',index=False)
    contrasts=pd.concat([series(t,i,s) for t in TRAITS for i,s in [(2,'contrasts'),(3,'contrasts'),(3,'matched_META_contrasts')]],ignore_index=True)
    if not pf["prsformer_contrasts"].empty:
        contrasts=pd.concat([contrasts,pf["prsformer_contrasts"]],ignore_index=True)
    contrasts.to_csv(src/'model_contrasts.csv',index=False)
    dec=decompose(perf);dec.to_csv(src/'decomposition.csv',index=False)
    for file in ['map.paired','predictability.discrimination','predictability.coverage','predictability.rules','dispersed.paired','contiguous_vs_dispersed']:
        try: frame=pd.concat([control(t,file) for t in TRAITS],ignore_index=True)
        except (ValueError,FileNotFoundError):
            if draft and file in ['dispersed.paired','contiguous_vs_dispersed']:continue
            raise
        frame.to_csv(src/(file+'.csv'),index=False)
    q=pd.read_csv(src/'FigureS8.csv')
    retention=[];abl=[];seed_totals=[]
    for t,name in zip(TRAITS,['Height','LDL-C','T2D']):
        p=perf.query("trait==@t and ancestry=='ALL'").set_index('method')
        m='auroc' if t=='t2dm' else 'r2'; metric='AUROC' if t=='t2dm' else 'predictive_R2'
        def contrast(a,b,t=t,metric=metric):
            d=contrasts.query("trait==@t and ancestry=='ALL' and metric==@metric and method==@b and reference==@a")
            if len(d)!=1:raise ValueError('Expected one paired contrast')
            v=d.iloc[0]
            if not np.isclose(p.loc[b,m]-p.loc[a,m],v.difference,atol=1e-8):raise ValueError('Paired and absolute results disagree')
            return ci(v.difference,v.ci_low,v.ci_high)
        for a,b,label in [('single.global','single.regional','EUR'),('universal.global.auto','universal.auto','META')]:
            save(0,'Trait|Weights|Test n|Metric|Global|BRICS|Gain (95% CI)',name,label,f"{p.loc[b,'n_evaluable']:,}",'AUROC' if m=='auroc' else 'R²',f'{p.loc[a,m]:.5f}',f'{p.loc[b,m]:.5f}',contrast(a,b))
        d=series(t,'s2','counts').query("map=='SINGLE'").sum(numeric_only=True)
        z=p.loc['single.regional']
        save(1,'Trait|Test n|Families|Cases|SNPs|In blocks|Empty blocks',name,f'{z.n_evaluable:,}',f'{z.families:,}',f'{int(z.n_cases):,}' if t=='t2dm' else '—',f'{int(d.n_weight_snps):,}',f'{int(d.n_assigned):,}',int(d.n_empty_blocks))
        for s,srcname in [('ranked_blocks','EUR'),('matched_META_atlas','META')]:
            v=series(t,1,s).variance_share.sort_values(ascending=False).cumsum().values
            save(2,'Trait|Weights|Top 1|Top 4|Top 10|Top 100|n to 50%|n to 90%',name,srcname,*[f'{100*v[k-1]:.2f}%' for k in [1,4,10,100]],*[int(np.searchsorted(v,k))+1 for k in [.5,.9]])
        for r in q[q.trait==t].nsmallest(5,'correction_rank').itertuples(index=False):
            save(3,'Trait|Block (GRCh38)|Input rank|Input %|Signed change|Correction %',name,r.block_id,r.rank,f'{100*r.variance_share:.3f}',f'{r.signed:+.5f}',f'{100*r.q:.2f}')
        cm=control(t,'map.paired').query("stratum=='ALL' and metric==@metric")
        seeds=cm.loc[~cm.seed.str.startswith('mean')].sort_values('seed')
        try:audit=control(t,'boundary_overlap')
        except (FileNotFoundError,ValueError):
            if not draft:raise
            audit=pd.concat([pd.read_csv(next((root/'controls'/t).glob(f'maps/*/seed-{s}/boundary_overlap.tsv')),sep='\t').assign(seed=s) for s in seeds.seed])
        audit['trait']=t;seed_totals.append(audit)
        for v in seeds.itertuples():
            a=audit[audit.seed.astype(str)==str(v.seed)].sum(numeric_only=True)
            if int(a.n_bins)!=2356 or a.n_snps!=d.n_assigned or a.native_internal_cuts!=a.control_internal_cuts:raise ValueError('Control audit failed')
            save(4,'Trait|Seed|Cuts retained|Consensus|Control|Difference (95% CI)',name,v.seed,f'{int(a.shared_internal_cuts)}/{int(a.native_internal_cuts)}',f'{v.native:.5f}',f'{v.control:.5f}',ci(v.native_minus_control,v.low,v.high))
        if not draft:
            for row in tbl[4]:
                if row['Trait']==name:row["Seed"]="C "+str(row["Seed"])
            dispersed=control(t,'dispersed.paired')
            subset=dispersed[(dispersed.stratum=='ALL')&(dispersed.metric==metric)&(~dispersed.seed.str.startswith('mean'))]
            if sorted(subset.seed.tolist())!=sorted(seeds.seed.tolist()):raise ValueError("Unmatched dispersed seeds")
            for v in subset.itertuples():
                save(4,'Trait|Seed|Cuts retained|Consensus|Control|Difference (95% CI)',name,"D "+str(v.seed),'n/a',f'{v.native:.5f}',f'{v.control:.5f}',ci(v.native_minus_control,v.low,v.high))
        g=p.loc['single.global',m];r=p.loc['single.regional',m]
        if not np.allclose(seeds.native,r,rtol=0,atol=1e-8):raise ValueError('Control mismatch')
        av=cm[cm.seed.str.startswith('mean')]
        lo,hi=(av.low.item(),av.high.item()) if len(av)==1 else (np.nan,np.nan)
        retention.append(dict(trait=t,metric=metric,n_maps=len(seeds),global_value=g,consensus=r,mean_control=seeds.control.mean(),
                retained_gain=(seeds.control.mean()-g)/(r-g) if r!=g else np.nan,consensus_minus_control=r-seeds.control.mean(),low=lo,high=hi))
        from evidence import folder,ARMS
        ab=folder(root,t,draft)
        for x in ['blocks','paired_contrasts','performance']:
            pd.read_csv(ab/(x+'.tsv'),sep='\t').to_csv(src/(t+'_ablation_'+x+'.csv'),index=False)
        z=pd.read_csv(src/'Figure3.csv').query('trait==@t').set_index('scenario')
        if not np.allclose([z.loc['intact','regional_value'],z.loc['intact','global_value']],[r,g],rtol=0,atol=1e-8):
            raise ValueError('Wrong ablation source')
        for arm,label in ARMS.items():
            row=z.loc[arm]; multiplier=100000 if t=='t2dm' else 1
            v=[multiplier*x for x in [row.loss_reduction,row.low,row.high]]
            save(5,'Trait|Blocks|Global|BRICS|Gain|Loss reduction (95% CI)',name,label,
                 f'{row.global_value:.5f}',f'{row.regional_value:.5f}',f'{row.gain:.5f}',
                 ci(*v,k=2 if t=='t2dm' else 5))
        if not draft:
            ae=pd.read_csv(ab/'prediction_contrasts.tsv',sep='\t');abl.append(ae)
            arms=set(ae.query("ancestry=='ALL'").scenario)
            must=set(ARMS)|{'correct_top10','correct_rest','drop_top4','only_top4','adjust_pc20','adjust_pc20_drop_top10'}
            if t=='ldl':must.update(['drop_chr19_triplet','correct_chr19_triplet','correct_outside_triplet','drop_chr19_flanks','correct_chr19_flanks','correct_outside_flanks','correct_outside_center'])
            if not must<=arms:raise ValueError(f'Missing {must-arms} for {t}')
        cut=pd.read_csv(src/'map.thresholds.csv').query("trait==@t and scope=='all_roster'")
        for v in cut.itertuples():
            size=f'{v.size_min:,}' if v.size_min==v.size_max else f'{v.size_min:,}–{v.size_max:,}'
            save(11,'Trait|Top|Per map|All maps|Any map|All / any|All / mean size',name,
              f'{v.upper_fraction:.0%}',size,f'{v.in_every_map:,}',f'{v.in_any_map:,}',f'{v.intersection_over_union:.1%}',f'{v.stable_fraction_of_avg_set:.1%}')
        for a,b in [('single.genomewide','Full genome'),('single.global','Covered global'),('single.regional','BRICS'),('single.ridge','Ridge'),('single.stack','Stack')]:
            v=p.loc[a]
            save(6,'Trait|Model|R² or AUROC|Loss|Slope|Mean error|AP',name,b,f'{v[m]:.5f}',f'{v.primary_loss:.6f}',f'{v.calibration_slope:.4f}',f'{v.mean_prediction_minus_outcome:+.5f}',f'{v.auprc:.5f}' if m=='auroc' else '—')
        for a,b in [('csx.population','PRS-CSx'),('disco','DiscoDivas')]:
            save(7,'Trait|Comparator|Comparator score|Block stack|Stack gain (95% CI)',name,b,f'{p.loc[a,m]:.5f}',f"{p.loc['block.stack',m]:.5f}",contrast(a,'block.stack'))
        for v in dec.query("trait==@t and source=='EUR'").itertuples():
            save(8,'Trait|Group|n|ΔR²|Δr²|Mean term|Scale term',name,v.ancestry,f'{v.n:,}',*[f'{x:+.5f}' for x in [v.delta_r2,v.delta_corr2,v.mean_gain,v.scale_gain]])
        d=control(t,'predictability.discrimination').query("stratum=='ALL'").set_index('score')
        v=d.loc['risk_plus_count']
        save(9,'Trait|Errors|Low count|Base|Base + count|Change (95% CI)',name,f'{int(v.n_high_error):,}',*[f'{d.loc[k,"auc"]:.5f}' for k in ('negative_count','risk_only','risk_plus_count')],ci(v.delta_auc_vs_risk_only,v.delta_low,v.delta_high))
        for v in pd.read_csv(src/'FigureS7.csv').query('trait==@t').itertuples():
            save(10,'Trait|Contrast|Raw difference|Relative change, % (95% CI)',name,v.comparison,f'{v.raw_estimate:+.5g}',ci(v.scaled_estimate,v.scaled_low,v.scaled_high,4))
    if abl:pd.concat(abl,ignore_index=True).to_csv(src/'ablation_contrasts.csv',index=False)
    pd.DataFrame(retention).to_csv(src/'map_retention.csv',index=False)
    pd.concat(seed_totals,ignore_index=True).to_csv(src/'boundary_overlap.csv',index=False)
    (tb/'titles.json').write_text(json.dumps(TITLES,indent=2))
    with pd.ExcelWriter(out/'brics_Tables.xlsx',engine='openpyxl') as wr:
        for i,rows in enumerate(tbl):
            name='TableS'+str(i) if i else 'Table1'
            frame=pd.DataFrame(rows);frame.to_csv(tb/(name+'.csv'),index=False)
            frame.to_excel(wr,sheet_name=name,startrow=2,index=False)
            ws=wr.sheets[name];ws.freeze_panes='B4';ws.sheet_view.showGridLines=False
            ws.merge_cells(start_row=1,start_column=1,end_row=1,end_column=len(frame.columns))
            ws['A1']=name.replace('Table','Table ')+'   '+TITLES[i]
            ws['A1'].font=Font(size=13,color='143653',bold=True);ws.row_dimensions[1].height=26
            for j,col in enumerate(frame.columns,1):
                ws.column_dimensions[get_column_letter(j)].width=max(12,max(len(str(v)) for v in [col,*frame[col]])+4)
                for k in range(3,len(frame)+4):
                    c=ws.cell(k,j);c.fill=PatternFill('solid',fgColor='125E66' if k==3 else ('EDF6F5' if k%2 else 'FFFFFF'))
                    c.font=Font(name='Calibri',size=11,bold=k==3,color='FFFFFF' if k==3 else '153846')
                    c.alignment=Alignment(horizontal='left' if j<3 else 'right')
                    ws.row_dimensions[k].height=19
            ws.auto_filter.ref=f'A3:{get_column_letter(len(frame.columns))}{len(frame)+3}'

        prsformer_summary.workbook(wr,pf)
        for name in ['ablation_contrasts','map.stability','map.pairs','map.ensemble','ensemble_bounds','contiguous_vs_dispersed']:
            path=src/(name+'.csv')
            if path.is_file():
                pd.read_csv(path).to_excel(wr,sheet_name=name,index=False)
                sheet=wr.sheets[name];sheet.freeze_panes='B2';sheet.auto_filter.ref=sheet.dimensions
                for c in sheet[1]:
                    c.font=Font(color='FFFFFF',bold=True);c.fill=PatternFill('solid',fgColor='125E66')
                    sheet.column_dimensions[c.column_letter].width=max(20,len(c.value)+3)
