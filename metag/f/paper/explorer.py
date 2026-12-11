"""Render a portable explorer from published TSVs. Counts are always read pairs."""
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path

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
    (folder/'explore.html').write_text(template.replace('/*__APP__*/',(HERE/'explorer.js').read_text(encoding='utf-8')).replace('__DATA__',payload),encoding='utf-8')
