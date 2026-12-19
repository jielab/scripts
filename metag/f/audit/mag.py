"""Competitive recruitment against a supplied bacterial MAG panel. All outputs are counts."""
from collections import Counter, defaultdict
from itertools import groupby
import gzip
import hashlib
from pathlib import Path
import re
import subprocess
from read_diagnostics import tsv_rows
from audit_io import write_rows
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
