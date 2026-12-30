"""Replay the native classifier in batches and the production panel/FASTQ writer on each sampled library."""

# Competitive recruitment against a supplied bacterial MAG panel. All outputs are counts.
from collections import Counter, defaultdict
from itertools import groupby
import gzip
import hashlib
from pathlib import Path
import re
import subprocess
from read_diagnostics import tsv_rows
from checks import write_rows
from stage_alignment import _mapper


def panel(manifest, target):
    manifest = Path(manifest)
    names = []
    seen = set()
    contigs = {}
    provenance = []
    with target.open('wb') as out:
        for r in tsv_rows(manifest):
            name = r['mag_id'].strip()
            if not name or name in seen:
                raise ValueError('Missing or duplicate MAG ID: ' + name)
            seen.add(name)
            source = manifest.parent / r['fasta']
            sha = hashlib.sha256()
            i = len(names)
            names.append(name)
            n = 0
            total = 0
            size = 0
            with (gzip.open if source.suffix == '.gz' else open)(source, 'rb') as h:
                for raw in h:
                    sha.update(raw)
                    if raw.startswith(b'>'):
                        if n and not size:
                            raise ValueError('Empty contig in ' + str(source))
                        key = f'g{i}c{n}'
                        n += 1
                        size = 0
                        contigs[key] = name
                        out.write(b'>' + key.encode() + b'\n')
                    elif raw.strip():
                        if not n:
                            raise ValueError('Expected FASTA header in ' + str(source))
                        seq = raw.strip()
                        size += len(seq)
                        total += len(seq)
                        out.write(seq + b'\n')
            if not n or not size:
                raise ValueError('Empty MAG FASTA: ' + str(source))
            provenance.append((name, str(source), n, total, sha.hexdigest(), r.get('taxid') or 'NA'))
    if not names:
        raise ValueError('Empty bacterial MAG manifest')
    return contigs, provenance


def classify_records(records, contigs):
    primary = {}
    for f in records:
        flag = int(f[1])
        if flag & (256 | 2048):
            continue
        key = flag & (64 | 128)
        if key not in (64, 128) or key in primary:
            raise ValueError('Unexpected primary mate flags')
        primary[key] = f
    if set(primary) != {64, 128}:
        raise ValueError('Mapper omitted a primary mate')
    a, b = primary[64], primary[128]
    if any(int(f[1]) & 4 for f in (a, b)):
        return 'unmapped_or_one_end', None, None
    if (a[2] != b[2] or any(not (int(f[1]) & 2) or not 20 <= int(f[4]) < 255 for f in (a, b))):
        return 'ambiguous_or_discordant', None, None
    for f in (a, b):
        ops = [(int(n), s) for n, s in re.findall(r'(\d+)([MIDNSHP=X])', f[5])]
        length = len(f[9])
        aligned = sum(n for n, s in ops if s in 'MI=X')
        cols = sum(n for n, s in ops if s in 'MID=X')
        nm = next((int(v[5:]) for v in f[11:] if v.startswith('NM:i:')), None)
        if not length or not cols or nm is None or aligned < .8 * length or nm > .05 * cols:
            return 'weak_alignment', None, None
    return 'panel_supported', contigs[a[2]], (a[2], (min(int(a[3]), int(b[3])) - 1) // 10000)


def mag_audit(cfg, manifest, items, tmp, dest, cores):
    mapper = _mapper(cfg, cfg.get('stage_alignment') or {})
    scratch = tmp / 'mag'
    scratch.mkdir()
    ref = scratch / 'reference.fa'
    contigs, meta = panel(manifest, ref)
    write_rows(
        dest /
        'mag_references.tsv',
        'mag_id fasta contigs bases uncompressed_sha256 taxid'.split(),
        meta)
    ids = {r[0]: str(r[-1]) for r in meta}
    # One index part is required so MAPQ compares all panel competitors.
    bases = sum(r[3] for r in meta)
    index = scratch / 'panel.mmi'
    subprocess.run([mapper, '-x', 'sr', '-I', str(bases + 1000000), '-t',
                   str(cores), '-d', str(index), str(ref)], check=True)
    ref.unlink()
    totals = []
    coverage = []
    agreement = []
    for item in items:
        c = item['cache']
        sid = item['name']
        counts = Counter()
        magcounts = Counter()
        windows = defaultdict(set)
        test = Counter()
        flags = tmp / f"hits_{item['idx']}"
        observed = flags.read_bytes() if flags.exists() else None
        cmd = [mapper,
               '-ax',
               'sr',
               '--secondary=yes',
               '-t',
               str(cores),
               str(index),
               str(c / 'R1.fastq.gz'),
               str(c / 'R2.fastq.gz')]
        with subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True) as proc:
            def sam():
                for row in proc.stdout:
                    if not row.startswith('@'):
                        yield row.rstrip('\n').split('\t')
            try:
                for j, (orig, (qname, records)) in enumerate(zip(tsv_rows(c / 'pairs.tsv.gz'),
                                                                 groupby(sam(), lambda f: f[0].split('/')[0]), strict=True)):
                    if qname != orig['ordinal']:
                        raise ValueError('MAG mapper ordinals do not match cache')
                    result, mag, window = classify_records(records, contigs)
                    state = orig['final_level']
                    if int(orig['kraken_taxid']) == 0 and observed is not None:
                        state = (
                            'unclassified_no_hits',
                            'unclassified_one_mate',
                            'unclassified_both_mates',
                            'unclassified_no_positions')[
                            observed[j]]
                    counts[state, orig['evidence'], result] += 1
                    if mag:
                        magcounts[mag] += 1
                        windows[mag].add(window)
                        if orig['evidence'] == 'mate_vote_downgrade':
                            verdict = 'unknown_MAG_taxid' if ids[mag] == 'NA' else (
                                'same_kraken_taxid' if ids[mag] == orig['kraken_taxid'] else 'other_taxid')
                            test[verdict] += 1
            except BaseException:
                proc.kill()
                raise
            if proc.wait():
                raise RuntimeError('minimap2 MAG alignment failed: ' + sid)
        if sum(counts.values()) != item['n']:
            raise ValueError('MAG stratum count mismatch')
        totals.extend((sid, *k, v) for k, v in sorted(counts.items()))
        coverage.extend((sid, m, n, len(windows[m])) for m, n in sorted(magcounts.items()))
        agreement.extend((sid, k, v) for k, v in sorted(test.items()))
        write_rows(dest / 'mag_recruitment.tsv', 'sample stratum split_evidence mapping pairs'.split(), totals)
        write_rows(
            dest / 'mag_windows.tsv',
            'sample mag_id mapped_pairs occupied_10kb_windows'.split(),
            coverage)
        write_rows(dest / 'mag_mate_review.tsv', 'sample originally_downgraded mapped_pairs'.split(), agreement)


def installed_river_mags(cfg, items, dest):
    """Find bacterial reference FASTAs from the published English river project in the installed catalog."""
    project = 'PRJEB85861'
    wanted = set()
    for p in sorted((Path(cfg['metadata_dir']) / 'summaries').glob('*assembly_summary*')):
        if not p.is_file() or p.name.endswith(('.partial', '.download', '.aria2')):
            continue
        with (gzip.open if p.suffix == '.gz' else open)(p, 'rt') as h:
            fields = []
            for line in h:
                if line.startswith('#'):
                    parts = line.lstrip('# ').rstrip().split('\t')
                    if parts[0] == 'assembly_accession':
                        fields = parts
                elif project in line and fields:
                    r = dict(zip(fields, line.rstrip('\r\n').split('\t')))
                    if r.get('bioproject') == project:
                        wanted.add(r['assembly_accession'])
    found = {}
    for catalog in sorted({x['summary']['panel_catalog'] for x in items if x['summary'].get('panel_catalog')}):
        if not wanted or not Path(catalog).is_file():
            continue
        for r in tsv_rows(catalog):
            acc = r.get('accession')
            if acc in wanted and r.get('group') == 'bacteria' and r.get('path'):
                path = Path(cfg['reference_raw']) / r['path']
                if path.is_file():
                    found[acc] = (acc, str(path), r.get('species_taxid') or 'NA')
    write_rows(dest / 'river_catalog.tsv', ['bioproject', 'matching_assembly_ids', 'available_bacterial_fastas'],
               [[project, len(wanted), len(found)]])
    if found:
        p = dest / 'installed_river_mags.tsv'
        write_rows(p, ['mag_id', 'fasta', 'taxid'], sorted(found.values()))
        return str(p)
    return None


# Small offline regression tests executed by the audit worker before database comparisons.
from tempfile import TemporaryDirectory
from fastq_stream import fragments, new_digest, update_digest
from rank_evidence import Lineages
from storage_layout import SampleProgress
from rank_evidence import MateVotes
from rank_workflow import emit
from rank_paper import analyze, Accuracy
from species_split import taxids
from taxonomy import Taxonomy


def fixture(folder):
    folder.mkdir(parents=True, exist_ok=True)
    tax = folder / 'taxonomy'
    tax.mkdir()
    (tax / 'nodes.dmp').write_text('1 | 1 | no rank |\n2 | 1 | superkingdom |\n10 | 2 | genus |\n11 | 10 | species |\n12 | 10 | species |\n')
    (tax /
     'names.dmp').write_text(''.join(f'{i} | fixture_{i} | | scientific name |\n' for i in (1, 2, 10, 11, 12)))
    line = Lineages(Taxonomy(tax))
    for m in (1, 2):
        with gzip.open(folder / f'R{m}.fastq.gz', 'wt') as h:
            for i in range(1, 5):
                h.write(f'@{i}/{m}\nACGTACGT\n+\nIIIIIIII\n')
    sample = dict(sample_id='fixture/check', r1=str(folder / 'R1.fastq.gz'), r2=str(folder / 'R2.fastq.gz'))
    d = new_digest()
    for a, b in fragments(sample['r1'], sample['r2']):
        update_digest(d, a, b)
    votes = MateVotes(line)
    hits = [b'11:5 |:| 11:5', b'11:5 |:| 0:5', b'11:5 |:| 12:5', b'0:5 |:| 0:5']
    for i in (4, 2, 1, 3):
        votes.review(i, 0 if i == 4 else 11, b'X\t' + hits[i - 1])
    votes.finish(folder / 'mates.bin', 4)
    if list(taxids(folder / 'mates.bin', 4)) != [11, 10, 10, 0]:
        raise ValueError('Mate vote regression')
    (folder / 'calls.bin').write_bytes(b''.join(i.to_bytes(8, 'little') for i in (11, 11, 11, 0)))
    (folder / 'hits.tsv').touch()
    gen = folder / 'ranked' / 'fixture' / 'check'
    gen.mkdir(parents=True)
    q = dict(
        fragments=4,
        input_digest=d.hexdigest(),
        taxids=str(
            folder /
            'calls.bin'),
        mate_taxids=str(
            folder /
            'mates.bin'))
    with SampleProgress('regression') as progress:
        progress.stage('fixture_bins')
        counts = emit(dict(classify_threads=1, split_gzip_level=1, rank_min_windows=3),
                      sample, line, q, folder / 'hits.tsv', set(), {}, gen, progress)
    s = dict(sample='fixture/check', file_sizes={}, taxonomy=str(tax),
             request=dict(raw=[[sample['r1']], [sample['r2']]], database='fixture', settings={'confidence': .1}), **counts)
    from common import atomic_json
    atomic_json(gen / 'summary.json', s)
    write_rows(gen / 'panel.tsv', ['taxid', 'role', 'reference'], [])
    return gen, s, line


def run(parent, dest):
    with TemporaryDirectory(dir=parent) as name:
        folder = Path(name)
        gen, s, line = fixture(folder)
        _, _, ranks, _, _, _, issues = analyze(gen, s, True, True, None, True, {})
        if ranks['species'] != 1 or ranks['genus'] != 2 or issues:
            raise ValueError('Fixture bins disagree')
        score = Accuracy(line)
        for a, b in ((11, 11), (11, 10), (12, 11), (0, 11)):
            score.add(a, b)
        row = next(r for r in score.tables('fixture')[0] if r[1:3] == ['species', 'ALL'])
        if row[7:10] != [1, 2, 2]:
            raise ValueError('Truth metric regression')
        bad = gen / 'bins/bacteria/species/11/R2.fastq.gz'
        with gzip.open(bad, 'wt') as h:
            h.write('@1/2\nTTTTTTTT\n+\nIIIIIIII\n')
        try:
            analyze(gen, s, True, True, None, True, {})
        except RuntimeError as e:
            if 'Physical bin mismatch' not in str(e):
                raise
        else:
            raise ValueError('Valid gzip with changed sequences passed integrity')
    write_rows(dest / 'selftest.tsv', ['test', 'result'], [(x, 'pass') for x in
                                                           ('mate_votes_and_ordinal_order', 'raw_to_bin_roundtrip', 'truth_confusion', 'changed_fastq_base_detected')])


# Replay
from array import array
from bisect import bisect_left
from itertools import accumulate
import json
import random

from common import sha256
from library_paths import union_snapshot
from ordinal_query import query_many
from rank_evidence import choose_panel, map_all
from rank_paper import truth_rows
from partitioned_build import check_record, runtime_state
from read_diagnostics import cache_ok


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
    regression = run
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
