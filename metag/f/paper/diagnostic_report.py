"""Summaries, denominator-labelled figures and a portable QC handoff."""

# Diagnostic report
# One-factor native Kraken comparisons on the same sampled ordinals.
from collections import Counter, defaultdict
from bisect import bisect_left
from itertools import accumulate
from pathlib import Path
import tempfile

from library_paths import union_snapshot
from ordinal_query import query_many
from taxonomy import Taxonomy
from rank_evidence import Lineages
from species_split import taxids
from read_diagnostics import tsv_rows, write_rows

FIELDS='sample mode library_id confidence initial_state new_state pairs same_taxid_pairs'.split()
TRUTH='sample method rank label labeled evaluable positives called tp fp fn precision recall f1'.split()


def compare(cfg, params, items, out):
    from rank_paper import Accuracy, truth_rows
    hits=Counter()
    changes=[]
    metrics=[]
    summary=[]
    requested=params.get('diagnostic_confidence') or []
    alt=params.get('diagnostic_library')
    if not requested and not alt:
        return
    if any(path is None for _,path,_ in items):
        raise ValueError('Sensitivity comparisons require raw input or an existing sample cache for every selected sample.')
    groups=defaultdict(list)
    for rec,path,s in items:
        if rec['sampled_pairs']:
            settings=s['request']['settings']
            groups[(s['request']['database'],float(settings['confidence']),int(settings['minimum_hit_groups']),
                    int(settings['minimum_base_quality']))].append((rec,path,s))
    work=Path(cfg['work_dir'])
    base=union_snapshot(cfg['library_dir'],work)
    other=union_snapshot(alt,work) if alt else None
    baseline_tax=Taxonomy(base['taxonomy_dir'])
    for (source,confidence,groups_min,qmin),batch in groups.items():
        if source!=base['identity']:
            raise ValueError('Historical split used another database. Select a matching base library in --config.')
        runs=[('replay',base,confidence)]+[('threshold',base,c) for c in dict.fromkeys(requested) if c!=confidence]
        if other:
            if other['identity']==source:
                raise ValueError('Alternate full library has the same identity as the base library.')
            runs.append(('library',other,confidence))
        samples=[dict(sample_id=r['sample'],r1=str(path/'R1.fastq.gz'),r2=str(path/'R2.fastq.gz')) for r,path,s in batch]
        for mode,snapshot,c in runs:
            taxonomy=baseline_tax if snapshot is base else Taxonomy(snapshot['taxonomy_dir'])
            line=Lineages(taxonomy)
            settings=dict(cfg,confidence=c,minimum_hit_groups=groups_min,minimum_base_quality=qmin,
                          database_layout='partitioned',union_memory_mapping=cfg.get('union_memory_mapping', False),classify_threads=cfg['classify_cores'])
            ends=list(accumulate(rec['sampled_pairs'] for rec,_,_ in batch))
            def observe(ordinal,taxid,raw):
                # Native output can be out of order. The global ordinal identifies the sample.
                sid=batch[bisect_left(ends,ordinal)][0]['sample']
                tokens=raw.rstrip().split(b'\t',4)[4].split(b'|:|')
                if len(tokens)!=2:
                    raise ValueError('Expected two independent Kraken mate hit lists')
                hit_mates=0
                valid=0
                for mate in tokens:
                    hit=False
                    for token in mate.split():
                        tag,length=token.split(b':')
                        if tag.isdigit() and length.isdigit() and int(length)>0:
                            valid+=int(length)
                            hit |= int(tag)>0
                    hit_mates+=int(hit)
                status=('no_unambiguous_positions' if not valid else
                        ['no_database_hits','hit_one_mate','hit_both_mates'][hit_mates])
                hits[sid,mode,snapshot['identity'],c,'classified' if taxid else 'unclassified',status]+=1
            with tempfile.TemporaryDirectory(dir=out) as tmp:
                results=query_many(settings,samples,snapshot,Path(tmp),taxonomy=taxonomy,observe=observe)
                for (rec,path,historical),query in zip(batch,results,strict=True):
                    previous_tax=baseline_tax
                    counts=Counter()
                    matched=Counter()
                    truth_path=params.get('truth')
                    labels=truth_rows(truth_path,rec['sample'],len(items)==1) if truth_path else iter(())
                    label=next(labels,None)
                    acc=Accuracy(line)
                    for row,new in zip(tsv_rows(path/'pairs.tsv.gz'),taxids(query['taxids'],rec['sampled_pairs']),strict=True):
                        old=int(row['kraken_taxid'])
                        old_level='unclassified' if old==0 else 'species' if previous_tax.describe(old)['species_taxid'] else 'higher'
                        new_level='unclassified' if new==0 else 'species' if taxonomy.describe(new)['species_taxid'] else 'higher'
                        counts[old_level,new_level]+=1
                        matched[old_level,new_level]+=int(old==new)
                        ordinal=int(row['ordinal'])
                        while label and label[0]<ordinal:
                            label=next(labels,None)
                        if label and label[0]==ordinal:
                            acc.add(label[1],new)
                    agree=sum(matched.values())
                    if mode=='replay' and agree!=rec['sampled_pairs']:
                        raise RuntimeError(f"Baseline replay differs for {rec['sample']}: {agree}/{rec['sampled_pairs']} same taxids. Check native executable, database and split settings before contrasting runs.")
                    prefix=[rec['sample'],mode,snapshot['identity'],c]
                    for k,n in sorted(counts.items()):
                        changes.append([*prefix,*k,n,matched[k]])
                    summary.append([*prefix,rec['sampled_pairs'],groups_min,qmin,agree,
                                    sum(n for (a,b),n in counts.items() if a=='unclassified' and b!='unclassified'),
                                    sum(n for (a,b),n in counts.items() if a=='higher' and b=='species'),
                                    sum(n for (a,b),n in counts.items() if b=='unclassified' and a!='unclassified'),
                                    sum(n for (a,b),n in counts.items() if b=='species'),acc.n])
                    if acc.n:
                        for name,rank,tag,*vals in acc.tables(rec['sample'])[0]:
                            if rank in ('species','genus') and tag=='ALL':
                                metrics.append([name,f'{mode}@{c}:{snapshot["identity"][:12]}',rank,tag,*vals])
    write_rows(out/'kraken_hit_evidence.tsv','sample mode library_id confidence call evidence pairs'.split(),
               [(*k,v) for k,v in sorted(hits.items())])
    write_rows(out/'matched_transitions.tsv',FIELDS,changes)
    write_rows(out/'matched_runs.tsv',FIELDS[:4]+
               'sampled_pairs minimum_hit_groups minimum_base_quality same_taxid_pairs newly_labeled higher_to_species lost_label species_calls matched_truth_pairs'.split(),summary)
    if params.get('truth'):
        write_rows(out/'matched_truth.tsv',TRUTH,metrics)


# Diagnostic report
from html import escape
import json
from statistics import mean,median
from zipfile import ZipFile,ZIP_DEFLATED

from read_diagnostics import QC_FIELDS, div, prepare

STAGE='sample dataset sample_type library_type input_pairs kraken_unclassified stayed_unclassified rescued lost_label species higher unclassified mate_downgrade species_pct any_label_pct species_among_labeled_pct raw_integrity truth_pairs'.split()


def percent(n,d):
    return div(100*n,d)


def stage_table(folder,out, metadata=None):
    moves=defaultdict(Counter)
    for r in tsv_rows(folder/'transitions.tsv'):
        moves[r['sample']][r['kraken_group']=='unclassified',r['final_group']=='unclassified']+=int(r['pairs'])
    evidence=defaultdict(Counter)
    for r in tsv_rows(folder/'evidence.tsv'):
        evidence[r['sample']][r['evidence']]+=int(r['pairs'])
    meta={r['sample']:r for r in tsv_rows(folder/'refine_status.tsv')} if (folder/'refine_status.tsv').exists() else {}
    if metadata:
        from run import meta as read_metadata
        for name,(material,library) in read_metadata(metadata).items():
            meta[name]={'sample_type':material,'library_type':library}
    stages=[]
    for s in tsv_rows(folder/'samples.tsv'):
        sid=s['sample']; n=int(s['pairs']); u=int(s['unclassified_pairs']); sp=int(s['species_pairs'])
        v=moves[sid]; e=evidence[sid]; m=meta.get(sid,{})
        if sum(v.values())!=n or v[True,True]+v[False,True]!=u or sp+int(s['higher_rank_pairs'])+u!=n:
            raise ValueError('Whole-split totals disagree: '+sid)
        values=[sid,sid.split('/')[0],m.get('sample_type','unknown'),m.get('library_type','unknown'),n,
                v[True,True]+v[True,False],v[True,True],v[True,False],v[False,True],sp,n-u-sp,u,
                e['mate_vote_downgrade'] if sum(e.values())==n else 'NA',percent(sp,n),percent(n-u,n),
                percent(sp,n-u),s['integrity'],s['truth_pairs']]
        stages.append(dict(zip(STAGE,values,strict=True)))
    write_rows(out/'sample_stages.tsv',STAGE,[s.values() for s in stages])
    return stages


def cohorts(stages,out):
    dataset=sorted({s['dataset'] for s in stages})
    columns='scope dataset samples nonempty_samples input_pairs fraction_all_pairs species higher unclassified pooled_species_pct mean_sample_species_pct median_sample_species_pct pooled_unclassified_pct mean_sample_unclassified_pct kraken_unclassified rescued lost_label'.split()
    all_pairs=sum(s['input_pairs'] for s in stages)
    result=[]
    for group in [*dataset,None]:
        rows=[s for s in stages if group is None or s['dataset']==group]
        valid=[s for s in rows if s['input_pairs']]
        n=sum(s['input_pairs'] for s in rows)
        sp,hi,u=(sum(s[k] for s in rows) for k in ('species','higher','unclassified'))
        p=[s['species_pct'] for s in valid]
        individual_u=[percent(s['unclassified'],s['input_pairs']) for s in valid]
        result.append(dict(zip(columns,['all' if group is None else 'dataset',group or 'ALL',len(rows),len(valid),n,
                      div(n,all_pairs),sp,hi,u,percent(sp,n),mean(p) if p else 'NA',median(p) if p else 'NA',
                      percent(u,n),mean(individual_u) if valid else 'NA',*[sum(s[k] for s in rows) for k in
                      ('kraken_unclassified','rescued','lost_label')]],strict=True)))
    write_rows(out/'cohort_summary.tsv',columns,[r.values() for r in result])
    return result


def barplot(path,title,legend,rows,maximum=100):
    """Each row uses one labelled denominator. Reach zero with every axis."""
    width=940; top=88; height=top+34*max(1,len(rows))+52; left=205; span=525
    colors=['#1769a4','#d37735','#237f6b']
    svg=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}"><rect width="100%" height="100%" fill="white"/><g font-family="sans-serif" fill="#15364d">']
    def text(x,y,t,size=14):
        svg.append(f'<text x="{x}" y="{y}" font-size="{size}">{escape(str(t))}</text>')
    text(14,29,title,22);text(14,53,legend,13)
    for i,(label,val,series) in enumerate(rows):
        y=top+i*34;text(14,y+7,label)
        if val=='NA':
            text(left,y+7,'no observations')
            continue
        svg.append(f'<rect x="{left}" y="{y-9}" width="{span*val/maximum:.3f}" height="19" fill="{colors[series%3]}"/>')
        text(left+span+15,y+6,f'{val:.2f}%')
    if not rows:text(14,top+8,'No sampled reads available for this comparison.')
    base=height-28
    svg.append(f'<path d="M{left} {base}h{span}" stroke="#879aa8"/>')
    for i in range(5):
        text(left+span*i/4-3,base+18,f'{maximum*i/4:g}%')
    path.write_text(''.join(svg)+'</g></svg>',encoding='utf-8')


def charts(out,groups,qc,stages):
    rows=[]
    for g in groups:
        rows.extend([(g['dataset']+' / pooled',g['pooled_species_pct'],0),(g['dataset']+' / equal sample',g['mean_sample_species_pct'],1)])
    mx=max([r[1] for r in rows if r[1]!='NA']+[1])
    barplot(out/'01_species_yield.svg','Species-level assignment yield','Pooled = all pairs weighted by depth. Equal sample = arithmetic mean of per-sample percentages.',rows,min(100,max(1,int(mx)+1)))
    rows=[]
    for g in groups:
        for i,k in enumerate(('species','higher','unclassified')):
            rows.append((g['dataset']+' / '+k,percent(g[k],g['input_pairs']),i))
    barplot(out/'02_split_outcomes.svg','Where did the input pairs finish?','Denominator: every input pair in the dataset. The three outcomes sum to 100%.',rows)
    values=defaultdict(list)
    ds={s['sample']:s['dataset'] for s in stages}
    for r in qc:
        if r['stratum'] in ('kraken_classified','kraken_unclassified'):
            values[ds[r['sample']],r['stratum'],r['mate']].append(float(r['q30_fraction'])*100)
    rows=[]
    for (group,st,mate),v in sorted(values.items()):
        rows.append((f'{group} / {"C" if st=="kraken_classified" else "U"} / R{mate}',mean(v),int(st=='kraken_unclassified')))
    barplot(out/'03_q30_by_kraken.svg','Base quality by first-pass Kraken call','C = classified, U = unclassified. Mean of sample Q30 percentages within each nonempty stratum.',rows)


def publish_report(folder,cfg,params,folders,expected):
    from rank_paper import read_sample
    from common import sha256
    out=folder/'diagnostics';out.mkdir()
    stages=stage_table(folder,out,params.get("metadata"))
    groups=cohorts(stages,out)
    recs=[];qc=[];items=[]
    for source in folders:
        rec,cache=prepare(source,Path(cfg['work_dir']),params.get('diagnostic_pairs',100000),params.get('diagnostic_seed',66137))
        with read_sample(source):
            if rec['split_sha256']!=expected[rec['sample']] or sha256(source/'summary.json')!=rec['split_sha256']:
                raise RuntimeError('Ranked split changed while reporting: '+rec['sample'])
            summary=json.loads((source/'summary.json').read_text())
        recs.append(rec);items.append((rec,cache,summary))
        if cache is not None:
            qc.extend(tsv_rows(cache/'qc.tsv'))
    fields='sample input_pairs requested_pairs sampled_pairs seed status split_sha256 database confidence'.split()
    write_rows(out/'sampling_status.tsv',fields,([r[k] for k in fields] for r in recs))
    write_rows(out/'sampled_read_qc.tsv',QC_FIELDS,([r[k] for k in QC_FIELDS] for r in qc))
    by_sample={r['sample']:r for r in stages}
    qc_groups=defaultdict(list)
    for row in qc:
        info=by_sample[row['sample']]
        qc_groups[(info['dataset'],info['sample_type'],info['library_type'],row['stratum'],row['mate'])].append(row)
    qc_cols=QC_FIELDS[5:]
    write_rows(out/'cohort_read_qc.tsv','dataset sample_type library_type stratum mate nonempty_samples sampled_reads'.split()+qc_cols,
       [(*key,len(rows),sum(int(r['reads']) for r in rows),*[round(mean(float(r[k]) for r in rows),8) for k in qc_cols])
        for key,rows in sorted(qc_groups.items())])
    strata={(r['sample'],r['mate'],r['stratum']):r for r in qc}
    contrasts=[]
    for stage in stages:
        for mate in ('1','2'):
            key=stage['sample'],mate
            classified=strata.get((*key,'kraken_classified'))
            unknown=strata.get((*key,'kraken_unclassified'))
            if classified and unknown:
                contrasts.append([stage['sample'],stage['dataset'],mate,classified['reads'],unknown['reads'],
                                  *[round(float(unknown[k])-float(classified[k]),8) for k in qc_cols]])
    write_rows(out/'within_sample_qc.tsv','sample dataset mate classified_reads unclassified_reads'.split()+
               ['U_minus_C_'+k for k in qc_cols],contrasts)
    charts(out,groups,qc,stages)
    compare(cfg,params,items,out)
    if (out/'matched_runs.tsv').exists():
        totals=defaultdict(Counter)
        for r in tsv_rows(out/'matched_runs.tsv'):
            key=(by_sample[r['sample']]['dataset'],r['mode'],r['confidence'],r['library_id'])
            for k in ('sampled_pairs','newly_labeled','lost_label'):
                totals[key][k]+=int(r[k])
        rows=[]
        for (ds,mode,c,lib),v in sorted(totals.items()):
            for i,k in enumerate(('newly_labeled','lost_label')):
                rows.append((f'{ds} {mode} {c} {["gain","loss"][i]}',percent(v[k],v['sampled_pairs']),i))
        maximum=max([v for _,v,_ in rows if v!='NA']+[1])
        barplot(out/'04_matched_calls.svg','Gains and losses relative to original Kraken calls',
                'Same sampled pairs in each run. Denominator: all sampled pairs per dataset and condition.',rows,min(100,max(1,int(maximum)+1)))
    files=sorted(out.glob('*.tsv'))
    matched=(out/'matched_runs.tsv').exists()
    allrow=groups[-1]
    summary=(f"{len(stages)} 个样本，共 {allrow['input_pairs']:,} 对。Kraken 初判未分类 {allrow['kraken_unclassified']:,} 对，"
             f"其中 {allrow['rescued']:,} 对在后续获标。最终 {allrow['species']:,} 对分到种。")
    status='；'.join(f'{escape(k)} {v}' for k,v in sorted(Counter(r['status'] for r in recs).items()))
    narrative=[summary,"", "数据集    样本数    总读对    合并种级%    等样本权重种级%    初判未分类中后续获标"]
    for r in groups:
        pct=lambda x: 'NA' if x=='NA' else f'{x:.2f}'
        narrative.append(f"{r['dataset']}    {r['samples']}    {r['input_pairs']:,}    {pct(r['pooled_species_pct'])}    {pct(r['mean_sample_species_pct'])}    {r['rescued']:,}")
    narrative+=["", f"读段抽样：{status}。", "种级分配率与分类准确率的分母不同。准确率评估需要独立真值。"]
    (out/'summary.txt').write_text('\n'.join(narrative)+'\n',encoding='utf-8')
    parts=['<!doctype html><html lang="zh"><meta charset="utf-8"><title>METAG 未分类读段诊断</title>',
      '<style>body{max-width:1050px;margin:40px auto;padding:0 18px;font:17px/1.6 sans-serif;color:#19384a}img{width:100%;height:auto}a{color:#075e99}section{padding:12px 0;border-top:1px solid #ccdbe4}</style><h1>METAG 首轮分类诊断</h1>',
      '<p>'+summary+'</p><p><a href="summary.txt">下载简版队列摘要</a></p>',f'<p>抽样状态：{status}。每样本上限 {params.get("diagnostic_pairs",100000):,} 对，种子 {params.get("diagnostic_seed",66137)}。每个样本独立、不放回，按原配对编号连接判定记录。小于上限的样本取全部。</p>',
      '<p>先看各样本深度、合并比例和等样本权重比例，再检查 R1/R2 的长度、Q30、N 和低复杂度。Q30、GC、N 的分母为本层全部碱基。低复杂度为单端 A/C/G/T 组成熵低于 1.2 bit。接头指标仅检测两个常见 Illumina/Nextera 短片段的完全匹配。两项均以本层读段为分母。各 QC 层可重叠。within_sample_qc 是同一样本、同一端的未分类减已分类差值。</p>',
      '<p>材料和建库信息来自已有 refine 记录或 --metadata。cohort_read_qc 对有观测值的样本等权。unknown 表示缺失。没有独立真值时，分到种的比例不能给出准确率。小样本质量差异也不能单独确定因果。</p>',
      '<p>'+('已完成同批读对的一次一因素复分类，见 matched_runs 和 matched_transitions。kraken_hit_evidence 区分没有可用位置、有效位置未命中、仅一端命中和两端均有命中。出现命中但未获标并不能单独证明具体阈值是原因。' if matched else '本次未运行换库或阈值实验。可用 --diagnostic-confidence 或 --diagnostic-library 在同一批读对上测试。')+'</p>']
    for img in sorted(out.glob('*.svg')):
        parts.append(f'<section>{img.read_text()}</section>')
    parts.extend([f'<p><a href="{f.name}">{f.name}</a></p>' for f in files])
    (out/'report.html').write_text(''.join(parts)+'</html>',encoding='utf-8')
    extras=['samples.tsv','transitions.tsv','evidence.tsv','evidence_qc.tsv','table1_classification.tsv',
            'refine_status.tsv','fig1_classification.png','truth_metrics.tsv']
    with ZipFile(folder/'metag_diagnostics.zip','w',compression=ZIP_DEFLATED,compresslevel=6) as z:
        for p in sorted(out.iterdir()):
            z.write(p,'diagnostics/'+p.name)
        for name in extras:
            if (folder/name).is_file():
                z.write(folder/name,'ranked/'+name)


# Render a portable explorer from published TSVs. Counts are always read pairs.
import csv

HERE = Path(__file__).resolve().parent

def rows(folder,name):
    p = folder/(name+'.tsv')
    if p.is_file():
        with p.open(encoding='utf-8',newline='') as f:
            yield from csv.DictReader(f,delimiter='\t')

def projection(folder,name,keys):
    return [{k:r[k] for k in keys.split()} for r in rows(folder,name)]

def write_species_evidence(folder, counts, denom, samples):
    """Summarize observed species bins. Sequence checks have their own denominators."""
    by_sample = {r['sample']: int(r['pairs']) for r in samples}
    reasons = defaultdict(Counter)
    sample_support = Counter()
    for r in rows(folder, 'target_species_evidence'):
        ds = r['sample'].split('/', 1)[0]
        key = (ds, r['taxid'], r['name'], r['group'])
        reasons[key][r['evidence']] += int(r['pairs'])
        sample_support[r['sample'], r['taxid']] += int(r['pairs'])

    panels = {(r['dataset'], r['taxid']): r for r in rows(folder, 'target_panel_by_dataset')}
    statuses = {r['sample']: r for r in rows(folder, 'refine_status')}
    blast = defaultdict(Counter)
    blast_refs = defaultdict(set)
    for r in rows(folder, 'refine_blast_by_bin'):
        if r['rank'] != 'species':
            continue
        c = blast[r['sample'].split('/', 1)[0], r['split_taxid']]
        tested = int(r['sampled_pairs'])
        if tested:
            blast_refs[r['sample'].split('/', 1)[0], r['split_taxid']].add(statuses[r['sample']]['blast_db_id'])
        c['tested_bins'] += tested > 0
        c['unevaluable_bins'] += tested == 0 and r['reference_scope'] in (
            'target_absent', 'close_relative_absent', 'background_absent')
        c['tested'] += tested
        c['supported'] += int(r['supports_bin_rank'])

    seals = defaultdict(Counter)
    seal_refs = defaultdict(set)
    for r in rows(folder, 'seal_bins'):
        key = r['sample'].split('/', 1)[0], r['bin_taxid']
        seal_refs[key].add(r['panel_id'])
        c = seals[key]
        c['tested'] += int(r['tested_pairs'])
        c['nuclear'] += int(r['target_nuclear'])

    columns = ('dataset group taxid name species_pairs positive_samples nonempty_samples '
               'input_pairs ppm top_sample top_sample_pairs top_sample_fraction ppm_excluding_top_sample '
               'nuclear refined_nuclear alignment_nuclear both_mates_kraken other_evidence_pairs '
               'panel_samples eligible_samples source_blast_scope blast_complete_positive_samples '
               'blast_tested_bins blast_unevaluable_bins blast_sampled_pairs blast_supports_bin_rank blast_db_count '
               'seal_tested_pairs seal_target_nuclear seal_panel_count evidence_status affected_samples')
    supported_groups = {'human', 'plant', 'mammal', 'virus'}
    evidence_types = ('nuclear', 'refined_nuclear', 'alignment_nuclear', 'both_mates_kraken')
    with (folder/'species_evidence_by_dataset.tsv').open('w', encoding='utf-8', newline='') as out:
        w = csv.writer(out, delimiter='\t', lineterminator='\n')
        w.writerow(columns.split())
        for (ds, (tid, name, group, _)), bins in sorted(counts.items()):
            if group not in supported_groups:
                continue
            pairs = sum(bins.values())
            c = reasons[ds, tid, name, group]
            affected = sum(sample_support[sid, tid] != n for sid, n in bins.items())
            n, total = denom[ds]
            top, peak = min(bins.items(), key=lambda item: (-item[1], item[0]))
            remaining = total - by_sample[top]
            rest_ppm = (pairs-peak)*1e6/remaining if remaining else 'NA'
            panel = panels.get((ds, tid), {})
            audited = blast[ds, tid]
            seal = seals.get((ds, tid), {})
            source_scope = group != 'virus'
            blast_done = sum(statuses.get(s, {}).get('blast') == 'complete' for s in bins)
            attribution = [c[k] for k in evidence_types]
            reasons_row = [*attribution, pairs-sum(attribution)] if not affected else ['NA'] * 5
            w.writerow([ds, group, tid, name, pairs, len(bins), n, total, 1e6*pairs/total, top,
                        peak, peak/pairs, rest_ppm, *reasons_row,
                        panel.get('panel_samples', 'NA'), panel.get('eligible_samples', 'NA'),
                        'source_species_bin' if source_scope else 'outside_scope',
                        blast_done if source_scope else 'NA', audited['tested_bins'],
                        audited['unevaluable_bins'], audited['tested'],
                        audited['supported'] if audited['tested'] else 'NA', len(blast_refs[ds, tid]),
                        seal.get('tested', 'NA'), seal['nuclear'] if seal.get('tested') else 'NA', len(seal_refs[ds, tid]),
                        'incomplete' if affected else 'matched', affected])


def write(folder, preview=False):
    samples=list(rows(folder,'samples'))
    if not samples:
        raise ValueError('Explorer requires at least one completed sample.')
    by_sample={r['sample']:i for i,r in enumerate(samples)}
    taxa={}
    catalog=[]
    bins=[[] for _ in samples]
    counts=defaultdict(Counter)
    by_cohort=defaultdict(list)
    for r in samples:
        by_cohort[r['sample'].split('/')[0]].append(r)
    for r in rows(folder,'taxa'):
        sid=r['sample']
        key=(r['taxid'],r['name'],r['group'],r['rank'])
        if key not in taxa:
            taxa[key]=len(catalog)
            catalog.append(key)
        pairs=int(r['pairs'])
        bins[by_sample[sid]].extend([taxa[key],pairs])
        if r['rank']=='species' and pairs:
            counts[sid.split('/')[0],key][sid]+=pairs
    denom={d:(sum(int(r['pairs'])>0 for r in ss),sum(int(r['pairs']) for r in ss))
           for d,ss in by_cohort.items()}
    with (folder/'species_recurrence.tsv').open('w',encoding='utf-8',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow('dataset taxid name group positive_samples nonempty_samples pairs input_pairs ppm top_sample top_sample_pairs top_sample_fraction'.split())
        for (dataset,(tid,name,group,_)),counter in sorted(counts.items()):
            n,total=denom[dataset]
            pairs=sum(counter.values())
            top,peak=sorted(counter.items(),key=lambda kv:(-kv[1],kv[0]))[0]
            w.writerow([dataset,tid,name,group,len(counter),n,pairs,total,1e6*pairs/total,top,peak,peak/pairs])
    write_species_evidence(folder, counts, denom, samples)
    qc=defaultdict(Counter)
    for r in rows(folder,'fastq_qc'):
        c=qc[r['sample'],r['mate']]
        bases=int(r['bases'])
        if bases:
            c['bases']+=bases
            c['q30']+=bases*float(r['q30_fraction'])
            c['gc']+=bases*float(r['gc_fraction'])
    compact={}
    for name,keys in {
        'qc':'sample scope taxid label expected observed difference',
        'targets':'sample group initial_pairs final_pairs exact_pairs',
        'seal_status':'sample state panel_id',
        'seal_bins':'sample panel_id bin_taxid bin_pairs tested_pairs panel_scope target_nuclear target_other_contig target_nonconcordant target_multilocus low_complexity shared_phocid shared_or_conflicting alternative_taxon weak_or_one_mate hit_limit panel_limited unique_nuclear_fragments nuclear_windows_10kb separated_nuclear_loci_10kb most_populated_window_pairs interpretation',
        'seal_loci':'sample bin_taxid accession contig_class window_10kb_start pairs distinct_fragment_spans',
        'sources':'sample group rank taxid name bin_pairs food_source split_evidence',
        'panel':'sample taxid name status eligible exact_pairs anchor_windows_capped split_min_windows',
        'support':'sample group taxid name evidence pairs',
        'status':'sample state sample_type library_type blast amr',
        'blast':'sample split_taxid name rank reference_scope sampled_pairs supports_bin_rank higher_rank_only different_lineage insufficient hit_limit missing_taxonomy panel_not_evaluable',
        'amr':'sample family assigned_pairs both_mates_pairs pairs_per_million',
        'viral':'sample category species_bin_pairs library_type interpretation',
        'evidence':'sample evidence pairs',
        'truth':'sample rank label method positives called tp fp fn precision recall f1',
    }.items():
        source={'qc':'evidence_qc','targets':'sample_targets','sources':'refine_sources','panel':'target_panel_qc','support':'target_species_evidence','status':'refine_status',
                'blast':'refine_blast_by_bin','amr':'refine_amr','viral':'refine_virus',
                'truth':'truth_metrics'}.get(name,name)
        compact[name]=projection(folder,source,keys)
    compact['fastq']=[dict(sample=s,mate=m,bases=int(c['bases']),q30=round(c['q30']/c['bases'],6),
                           gc=round(c['gc']/c['bases'],6)) for (s,m),c in qc.items() if c['bases']]
    data=dict(samples=samples,catalog=catalog,bins=bins,detail=compact,preview=preview)
    payload=json.dumps(data,ensure_ascii=False,separators=(',',':')).replace('&','\\u0026').replace('<','\\u003c').replace('>','\\u003e')
    template=(HERE/'explorer.html').read_text(encoding='utf-8')
    (folder/'explore.html').write_text(template.replace('__DATA__',payload),encoding='utf-8')
