"""Small offline regression tests executed by the audit worker before database comparisons."""
from pathlib import Path
import gzip
from tempfile import TemporaryDirectory
from fastq_stream import fragments, new_digest, update_digest
from rank_evidence import Lineages
from rank_progress import SampleProgress
from rank_votes import MateVotes
from rank_workflow import emit
from rank_paper import analyze, Accuracy
from species_split import taxids
from taxonomy import Taxonomy
from audit_io import write_rows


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
