"""Replay the native classifier in batches and the production panel/FASTQ writer on each sampled library."""
from array import array
from bisect import bisect_left
from collections import Counter, defaultdict
from itertools import accumulate
from pathlib import Path
from tempfile import TemporaryDirectory
import gzip
import json
import random

from common import sha256
from library_paths import union_snapshot
from ordinal_query import query_many
from rank_evidence import Lineages, choose_panel, map_all
from rank_paper import Accuracy, truth_rows, analyze
from partitioned_build import check_record, runtime_state
from rank_progress import SampleProgress
from rank_votes import MateVotes
from rank_workflow import emit
from read_diagnostics import cache_ok, tsv_rows
from audit_io import write_rows
from species_split import taxids
from taxonomy import Taxonomy


def level(line, t):
    return 'unclassified' if not t else 'species' if line.tax.species(t) else 'higher'


def controls(batch, tmp, seed):
    """Small same-reference plant positive controls and random negatives. No raw study reads used."""
    rng = random.Random(seed)
    base = batch[0]['summary']
    panel_rows = (row for item in batch for row in tsv_rows(item['folder'] / 'panel.tsv'))
    ref = next((r for r in panel_rows if r['role'].startswith(
        'plant') and Path(r['reference']).is_file()), None)
    tmp.mkdir()
    truth = []
    pairs = []
    if ref:
        refpath = Path(ref['reference'])
        with (gzip.open if refpath.suffix == '.gz' else open)(refpath, 'rt') as h:
            buf = ''
            used = 0
            for row in h:
                if row.startswith('>'):
                    buf = ''
                    continue
                sequence = buf + row.strip().upper()
                end = len(sequence) - len(sequence) % 10000
                for start in range(0, end, 10000):
                    offset = start + rng.randrange(9600)
                    frag = sequence[offset:offset + 350]
                    if set(frag) <= set('ACGT'):
                        pairs.append((frag[:100], frag[-100:].translate(str.maketrans('ACGT', 'TGCA'))[::-1]))
                        truth.append(int(ref['taxid']))
                    used += 1
                    if len(pairs) >= 128 or used >= 4096:
                        break
                if len(pairs) >= 128 or used >= 4096:
                    break
                buf = sequence[end:]
    for _ in range(128):
        pairs.append(tuple(''.join(rng.choices('ACGT', k=100)) for _ in range(2)))
        truth.append(0)
    for mate in (1, 2):
        with gzip.open(tmp / f'R{mate}.fastq.gz', 'wt') as h:
            for i, pair in enumerate(pairs, 1):
                h.write(f'@{i}/{mate}\n{pair[mate - 1]}\n+\n' + 'I' * 100 + '\n')
    return dict(name='control', cache=tmp, n=len(pairs), summary=base, control=True, labels=truth,
                control_source=(ref['reference'] if ref else None))


def native(cfg, snapshot, line, batch, work):
    ends = list(accumulate(item['n'] for item in batch))
    reviewers = [MateVotes(line) for item in batch]
    labels = [bytearray(item['n']) for item in batch]

    def observe(ordinal, t, raw):
        j = bisect_left(ends, ordinal)
        i = ordinal - (ends[j - 1] if j else 0)
        rv = reviewers[j]
        rv.review(i, t, raw)
        ends_text = raw.rsplit(b'\t', 1)[1].strip().split(b'|:|')
        hit = [any(token.split(b':', 1)[0] not in (b'A', b'0') for token in mate.split()) for mate in ends_text]
        # Preserve whether a zero-hit pair had any unambiguous position.
        code = sum(hit)
        if not code and not any(tok.startswith(b'0:') for end in ends_text for tok in end.split()):
            code = 3
        vote = 0
        if line.tax.rank.get(t) == 'species':
            chain = rv.line.chain(t)
            a, b = (rv.support(t, m, chain) for m in ends_text)
            if a is None or b is None:
                vote = 1
            elif a == b == t:
                vote = 2
            elif t in (a, b):
                vote = 3
            else:
                vote = 4
        labels[j][i - 1] = code + 4 * vote
    samples = [dict(sample_id=x['name'], r1=str(x['cache'] / 'R1.fastq.gz'),
                    r2=str(x['cache'] / 'R2.fastq.gz')) for x in batch]
    results = query_many(cfg, samples, snapshot, work, taxonomy=line.tax, observe=observe)
    for i, (item, q, rv, sample) in enumerate(zip(batch, results, reviewers, samples, strict=True)):
        path = work / f'mates.{i}.bin'
        rv.finish(path, item['n'])
        q['mate_taxids'] = str(path)
        q['sample_input'] = sample
    return results, labels


def metrics(out, sid, mode, scorers):
    fields = 'sample scenario set rank label labeled evaluable positives called tp fp fn precision recall f1'.split()
    write_rows(out / 'accuracy.tsv', fields, ([sid, mode, key, *row[1:]] for key, sc in scorers.items() if sc.n
                                              for row in sc.tables(sid)[0] if row[2] == 'ALL' or row[1] == 'group'))


def sample_run(cfg, item, q, hitcodes, line, mode, out, work, baseline, opts, single):
    sid = item['name']
    real = not item.get('control')
    n = q['fragments']
    s = item['summary']
    kcalls = list(taxids(q['taxids'], n))
    mcalls = list(taxids(q['mate_taxids'], n))
    old = list(tsv_rows(item['cache'] / 'pairs.tsv.gz')) if real else []
    if real and len(old) != n:
        raise ValueError('Cached pair count differs from replay')
    if real and mode == 'baseline':
        if any(k != int(r['kraken_taxid']) or m != int(r['mate_review_taxid'])
               for k, m, r in zip(kcalls, mcalls, old, strict=True)):
            raise ValueError('Native taxids or per-mate review differ from production for ' + sid)
    if real:
        labels = Counter((level(line, k), ('no_hits', 'one_mate', 'both_mates', 'no_unambiguous')[h % 4],
                          ('not_species', 'silent_mate', 'both_exact',
                           'one_exact_other_broader', 'neither_exact')[h // 4],
                          'retained' if m == k else 'downgraded', r['evidence']) for k, m, h, r in zip(kcalls, mcalls, hitcodes, old, strict=True))
        write_rows(out / 'hit_evidence.tsv', 'sample scenario initial_rank hit_pattern vote_pattern mate_review historical_final_reason pairs'.split(),
                   [(sid, mode, *k, v) for k, v in sorted(labels.items())])
    if mode == 'alternate_library':
        counts = Counter((r['final_level'], 'unclassified' if int(r['kraken_taxid']) == 0 else 'labeled',
                          level(line, k)) for r, k in zip(old, kcalls, strict=True)) if real else Counter()
        write_rows(out / 'alternate_first_pass.tsv', 'sample historical_final historical_kraken alternate_kraken pairs'.split(),
                   [(sid, *k, v) for k, v in sorted(counts.items())])
        return
    settings = dict(cfg, **s['request']['settings'])
    settings['confidence'] = cfg['confidence']
    settings['reference_raw'] = s['request'].get('reference_raw', cfg['reference_raw'])
    settings['stage_alignment'] = dict(cfg.get('stage_alignment') or {}, representatives=s['panel_catalog'])
    counts = Counter(kcalls)
    refs, eligible, omitted, _ = choose_panel(settings, line, counts, work)
    write_rows(out / 'trial_omitted.tsv', 'sample scenario taxid kraken_pairs reason'.split(),
               [(sid, mode, t, counts[t], reason) for t, reason in sorted(omitted.items())])
    with SampleProgress(sid) as progress:
        sparse, seeds, _ = map_all(settings, q['sample_input'], refs, zip(
            kcalls, mcalls), line, work, n, q['input_digest'], progress)
        progress.stage('write_bins')
        gen = work / 'bins_out'
        gen.mkdir()
        stats = emit(settings, q['sample_input'], line, q, sparse, eligible, seeds, gen, progress)
    # Independently stream the temporary FASTQ against its assignment ordinal and original sampled input.
    receipt = dict(sample=sid, pairs=n, file_sizes={}, request={'raw': [[q['sample_input']['r1']], [q['sample_input']['r2']]]},
                   input_digest=q['input_digest'])
    _, _, _, _, _, _, issues = analyze(gen, receipt, True, True, None, single, {})
    if issues:
        raise ValueError('Trial FASTQ/assignment disagreement: ' + str(issues[:2]))
    write_rows(out / 'panel.tsv', 'sample scenario taxid eligible anchors_capped voted_pairs'.split(),
               [(sid, mode, r['species_taxid'], int(r['species_taxid'] in eligible), seeds.get(r['species_taxid'], 0), counts[r['species_taxid']]) for r in refs])
    rates = Counter()
    moves = Counter()
    reasons = Counter()
    species = Counter()
    sc = {k: Accuracy(line) for k in ('all', 'new_species', 'positive_control', 'negative_control')}
    flags = Counter()
    changes = Counter()
    labeled = {}
    if real and opts.get('truth'):
        selected = {int(r['ordinal']) for r in old}
        labeled = {i: t for i, t in truth_rows(opts['truth'], sid, single) if i in selected}
    final = array('Q')
    for j, r in enumerate(tsv_rows(gen / 'assignments.tsv.gz')):
        t = int(r['final_taxid'])
        final.append(t)
        lev = level(line, t)
        orig = int(old[j]['final_taxid']) if real else 0
        orig_level = level(line, orig) if real else 'control'
        start = level(line, kcalls[j])
        rates[lev] += 1
        if lev == 'species':
            species[t] += 1
        ref = int(baseline[j]) if baseline is not None else t
        moves[orig_level, level(line, ref), start, lev, ref == t] += 1
        reasons[start, lev, r['evidence']] += 1
        gained = (lev == 'species' and level(line, ref) != 'species')
        flags['gained'] += gained
        flags['lost'] += lev != 'species' and level(line, ref) == 'species'
        flags['switch'] += lev == 'species' and level(line, ref) == 'species' and ref != t
        truth = labeled.get(int(old[j]['ordinal'])) if real else item['labels'][j]
        if baseline is not None and (lev == 'species' or level(line, ref) == 'species') and ref != t:
            changes[ref, t] += 1
        if truth is not None:
            sc['all'].add(truth, t)
            if gained:
                sc['new_species'].add(truth, t)
            if not real:
                sc['positive_control' if truth else 'negative_control'].add(truth, t)
    if len(final) != n or sum(rates.values()) != n or rates['species'] != stats['exact_species_pairs']:
        raise ValueError('Trial yield does not reconcile to physical temporary bins')
    metrics(out, sid, mode, sc)
    funnel = []
    for stage, calls in (('kraken', kcalls), ('mate_review', mcalls), ('physical_bins', final)):
        distribution = Counter(level(line, t) for t in calls)
        for rank in ('species', 'higher', 'unclassified'):
            count = distribution[rank]
            funnel.append((sid, mode, stage, rank, count, n, round(count / n, 8) if n else 'NA'))
    write_rows(out / 'funnel.tsv', 'sample scenario stage rank pairs input_pairs fraction'.split(), funnel)
    write_rows(out / 'truth_coverage.tsv',
               'sample scenario label_source input_pairs labeled_pairs new_species_pairs new_species_labeled_pairs'.split(),
               [(sid, mode, ('control' if not real else 'truth_file' if opts.get('truth') else 'not_supplied'),
                 n, sc['all'].n, flags['gained'], sc['new_species'].n)])
    write_rows(out / 'changed_assignments.tsv',
               'sample scenario baseline_taxid baseline_rank trial_taxid trial_rank pairs'.split(),
               [(sid, mode, before, level(line, before), after, level(line, after), count)
                for (before, after), count in sorted(changes.items())])
    write_rows(out / 'yield.tsv', 'sample is_control scenario confidence pairs initial_species final_species higher unclassified species_taxa singleton_species gained_species_pairs lost_species_pairs changed_species_id'.split(),
               [[sid, int(not real), mode, cfg['confidence'], n, sum(level(line, k) == 'species' for k in kcalls), rates['species'], rates['higher'],
                 rates['unclassified'], len(species), sum(v == 1 for v in species.values()), flags['gained'], flags['lost'], flags['switch']]])
    write_rows(out / 'transitions.tsv', 'sample scenario historical_final sampled_baseline_final initial_rank final_rank same_final_as_sampled_baseline pairs'.split(),
               [(sid, mode, *k, v) for k, v in sorted(moves.items())])
    if not real:
        control_rows = []
        for key in ('positive_control', 'negative_control'):
            acc = sc[key]
            for row in acc.tables(sid)[0]:
                if row[1] == 'species' and row[2] == 'ALL':
                    control_rows.append([sid, mode, key, row[4], row[6], row[7],
                                         'not_run' if not row[4] else 'review' if (row[7] == 0 if key == 'positive_control' else row[6] > 0) else 'observed'])
        write_rows(
            out / 'control_checks.tsv',
            'sample scenario control tested called_species correct_species outcome'.split(),
            control_rows)
    write_rows(out / 'reasons.tsv', 'sample scenario initial_rank final_rank evidence pairs'.split(),
               [(sid, mode, *k, v) for k, v in sorted(reasons.items())])
    write_rows(out / 'species_bins.tsv', 'sample scenario group taxid name pairs'.split(),
               [(sid, mode, line.group(t), t, line.tax.name.get(t, ''), v) for t, v in sorted(species.items())])
    return final


def checked_index_payloads(db, dest):
    rows = []
    failures = []
    for root, files in ((db['db_dir'], db['files']), (db['taxonomy_dir'], db['taxonomy_files'])):
        for name, item in files.items():
            path = Path(root) / name
            print('Checking SHA256:', path, flush=True)
            try:
                before = runtime_state(path)
                check_record(path, item, full=True)
                if before != runtime_state(path):
                    raise ValueError('File changed while being hashed')
                outcome, detail = 'pass', ''
            except (RuntimeError, OSError, ValueError) as exc:
                outcome, detail = 'failed', str(exc)
                failures.append(str(path))
            rows.append((str(path), item['sha256'], outcome, detail))
    write_rows(dest / 'index_checks.tsv', ['path', 'expected_sha256', 'status', 'detail'], rows)
    if failures:
        raise ValueError(f'{len(failures)} index payloads failed; see index_checks.tsv')
    return True


def with_failure_logs(action, scratch, dest, *args):
    try:
        return action(*args)
    except Exception:
        dest.mkdir(parents=True, exist_ok=True)
        for path in scratch.glob('*.log'):
            with path.open('rb') as src:
                src.seek(max(0, path.stat().st_size - 65536))
                (dest / path.name).write_bytes(src.read())
        raise


def compare(spec, dest, step, stages):
    from mag import mag_audit, installed_river_mags
    from selftest import run as regression
    cfg = spec['cfg']
    opts = spec['options']
    opts = dict(opts)
    if opts['truth'] and not Path(opts['truth']).is_file():
        stages.append(['truth_input', 'failed', 'Truth file missing: ' + opts['truth']])
        opts['truth'] = None
    items = []
    out = Path(spec['out'])
    for i, folder in enumerate(map(Path, spec['folders']), 1):
        key = out / 'samples' / str(i) / 'cache.json'
        if not key.exists():
            stages.append([f'sample_{i}', 'failed', 'No completed sampling receipt'])
            continue
        cache = json.loads(key.read_text())
        s = json.loads((folder / 'summary.json').read_text())
        path = Path(cache['path'])
        if sha256(folder / 'summary.json') != cache['split_sha256'] or not cache_ok(path):
            stages.append([f'sample_{i}', 'failed', 'Source publication or cache changed'])
            continue
        if cache['pairs']:
            items.append(dict(name=s['sample'], folder=folder, summary=s, cache=path, n=cache['pairs'], idx=i))
        else:
            stages.append([f'sample_{i}', 'not_run', 'Empty library'])
    tempbase = Path(cfg['work_dir']) / 'cache' / 'audit_tmp'
    tempbase.mkdir(parents=True, exist_ok=True)
    if not opts['mag_manifest'] and any(x['name'].split('/')[0].lower() == 'england' for x in items):
        opts['mag_manifest'] = step('installed_river_reference_search', installed_river_mags, cfg, items, dest)
    if not opts['mag_manifest']:
        stages.append(['bacterial_MAG_recruitment', 'not_run',
                      'No bacterial MAG FASTA manifest supplied or discovered'])
    if not opts['alternate_library']:
        stages.append(['alternate_library', 'not_run', 'No second METAG full library supplied'])
    with TemporaryDirectory(dir=tempbase) as tmp:
        tmp = Path(tmp)
        step('offline_regression_tests', regression, tmp, dest)
        core = dict(cfg, classify_cores=opts['cores'], classify_threads=max(1, opts['cores'] - 2),
                    classify_memory_gib=opts['mem_gib'] or cfg['rank_classify_memory_gib'],
                    work_dir=str(Path(cfg['work_dir']) / 'main/ranked'), database_layout='partitioned',
                    union_memory_mapping=cfg.get('rank_union_memory_mapping', False))
        db = step('full_library_inventory', union_snapshot, cfg['library_dir'], cfg['work_dir'])
        verified = False
        if not opts['full_index_check']:
            stages.append(['full_index_sha256', 'not_run', 'Structural checks selected; --full-index-check reads all payload bytes'])
        if db and opts['full_index_check']:
            verified = bool(step('full_index_sha256', checked_index_payloads, db, dest))
        if not db or (opts['full_index_check'] and not verified):
            stages.append(['native_replay', 'not_run', 'Reference verification failed'])
            if opts['mag_manifest'] and items:
                step(
                    'bacterial_MAG_recruitment',
                    mag_audit,
                    cfg,
                    opts['mag_manifest'],
                    items,
                    tmp,
                    dest,
                    opts['cores'])
            return
        write_rows(dest / 'reference.tsv', ['identity', 'category', 'hash_file', 'bytes', 'full_sha256_checked'],
                   [(db['identity'], p.split('/')[0], p, (Path(db['db_dir']) / p).stat().st_size, int(verified)) for p in db['hashes']])
        categories = db['context']['categories']
        write_rows(dest / 'library_categories.tsv', ['category', 'state'],
                   [(cat, 'present') for cat in categories] +
                   [(cat, 'absent') for cat in db['context']['absent_categories']])
        alt = None
        if opts['alternate_library']:
            alt = step(
                'alternate_library_inventory',
                union_snapshot,
                opts['alternate_library'],
                cfg['work_dir'])
            if alt and alt['identity'] == db['identity']:
                stages.append(['alternate_library', 'failed', 'Both libraries have the same identity'])
                alt = None
        groups = defaultdict(list)
        for x in items:
            s = x['summary']['request']
            st = s['settings']
            if s['database'] != db['identity']:
                stages.append([x['name'], 'failed', 'Current index identity differs from historical split'])
                continue
            groups[st['confidence'], st['minimum_hit_groups'], st['minimum_base_quality']].append(x)
        for gi, ((conf, hit, qmin), batch) in enumerate(groups.items(), 1):
            control = step(f'controls_{gi}', controls, batch, tmp / f'control{gi}', opts['seed'])
            if control:
                control['name'] = f'control/group{gi}'
                if any(control['name'] == x['name'] for x in batch):
                    control['name'] = '_audit_' + control['name']
                if not any(control['labels']):
                    stages.append(['plant_positive_control', 'not_run', 'No usable plant panel sequence'])
                batch = [*batch, control]
                write_rows(dest / f'controls_{gi}.tsv', ['sample', 'true_taxid', 'pairs', 'plant_reference'],
                           [(control['name'], t, c, control['control_source'] or '') for t, c in Counter(control['labels']).items()])
            modes = [('baseline', db, conf)]
            if opts['confidence'] != conf:
                modes.append(('threshold', db, opts['confidence']))
            else:
                stages.append([f'threshold_group_{gi}', 'not_run', 'Comparison confidence equals original'])
            if alt:
                modes.append(('alternate_library', alt, conf))
            baseline = {}
            for mode, snap, c in modes:
                line = Lineages(Taxonomy(snap['taxonomy_dir']))
                settings = dict(core, confidence=c, minimum_hit_groups=hit, minimum_base_quality=qmin)
                with TemporaryDirectory(dir=tmp) as t:
                    work = Path(t)
                    result = step(f'native_{gi}_{mode}', with_failure_logs, native, work,
                                  dest / f'group{gi}' / mode / 'native_failure', settings, snap, line, batch, work)
                    if not result:
                        continue
                    for j, (x, query, codes) in enumerate(zip(batch, *result, strict=True)):
                        key = x['name']
                        if mode != 'baseline' and key not in baseline:
                            stages.append([key + ' ' + mode, 'failed', 'Missing matched baseline'])
                            continue
                        if mode == 'alternate_library' and x.get('control'):
                            continue
                        target = dest / f'group{gi}' / mode / str(j + 1)
                        target.mkdir(parents=True, exist_ok=True)
                        with TemporaryDirectory(dir=work) as scratch:
                            scratch = Path(scratch)
                            f = step(key + ' ' + mode, with_failure_logs, sample_run, scratch, target / 'failure',
                                     settings, x, query, codes, line, mode, target, scratch,
                                     baseline.get(key), opts, len(spec['folders']) == 1)
                            if mode == 'baseline' and f is not None:
                                baseline[key] = f
                                if not x.get('control'):
                                    (tmp / f"hits_{x['idx']}").write_bytes(bytes(v % 4 for v in codes))
                            if x.get('control') and (target / 'control_checks.tsv').is_file():
                                for row in tsv_rows(target / 'control_checks.tsv'):
                                    if row['outcome'] == 'review':
                                        stages.append([key + ' ' + mode + ' ' + row['control'], 'review',
                                                       'See control_checks.tsv for called and correct pairs'])
        if opts['mag_manifest'] and not items:
            stages.append(['bacterial_MAG_recruitment', 'not_run', 'No nonempty sampled inputs'])
        if opts['mag_manifest'] and items:
            step(
                'bacterial_MAG_recruitment',
                mag_audit,
                cfg,
                opts['mag_manifest'],
                items,
                tmp,
                dest,
                opts['cores'])
