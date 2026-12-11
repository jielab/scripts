"""One-factor native Kraken comparisons on the same sampled ordinals."""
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
