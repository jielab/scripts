"""Compare educational-attainment colocalization across all screened food traits at rs1620977.

Use the current FLT run only. One row per screened food records whether the
selected regional windows cover the same focal GRCh38 position.
"""
import argparse
import csv
import math
import os
import tempfile
from pathlib import Path




FOCAL_POSITION = 72_263_459
PRIMARY_PRIOR = 1e-5
RESULT_COLUMNS = (
    'source', 'lead', 'start', 'end', 'n_shared', 'PP_H3', 'PP_H4', 'shared_lead',
    'PP_SNP_given_H4', 'credible_set_size'
)


def read_table(path, delimiter=','):
    with path.open(newline='', encoding='utf-8-sig') as source:
        yield from csv.DictReader(source, delimiter=delimiter)


def screen_labels(rows):
    labels = {}
    for row in rows:
        if row['outcome'] != 'edu':
            continue
        food = row['food']
        if food in labels:
            raise ValueError(f'Duplicate education screen row for {food}')
        labels[food] = row['food_label']
    if not labels:
        raise ValueError('No education traits in the screen')
    return labels


def regional_windows(root, foods):
    for food in foods:
        path = root / 'followup' / 'edu' / food / '03placo' / 'coloc-results.csv'
        if path.is_file():
            for row in read_table(path):
                yield dict(row, source=path.relative_to(root).as_posix(),
                           pair_food=food, pair_outcome='edu')


def summarize(labels, rows):
    totals = dict.fromkeys(labels, 0)
    focal = {}
    for row in rows:
        if row.get('pair_outcome') != 'edu' or not str(row.get('source')).endswith('/coloc-results.csv'):
            continue
        food = row['pair_food']
        if food not in labels:
            raise ValueError(f'Colocalization food missing from education screen: {food}')
        if not math.isclose(float(row['p12']), PRIMARY_PRIOR, rel_tol=1e-9):
            continue
        totals[food] += 1
        if (str(row['chr']).removeprefix('chr') not in ('1', '1.0')
                or not float(row['start']) <= FOCAL_POSITION <= float(row['end'])):
            continue
        if food in focal:
            raise ValueError(f'Multiple primary-prior windows spanning rs1620977 for {food}')
        if row['status'] == 'ok':
            pp = float(row['PP_H4'])
            if not math.isfinite(pp) or not 0 <= pp <= 1:
                raise ValueError(f'Invalid shared-variant posterior for {food}: {pp}')
        focal[food] = row
    result = []
    for food, label in labels.items():
        hit = focal.get(food)
        status = ('no_regional_results' if not totals[food] else 'no_covering_window')
        if hit:
            status = hit['status']
        record = dict(food=food, food_label=label, focal_variant='rs1620977',
                      chromosome=1, position_grch38=FOCAL_POSITION, p12=PRIMARY_PRIOR,
                      primary_prior_window_count=totals[food], status=status)
        record.update({key: hit.get(key) if hit else None for key in RESULT_COLUMNS})
        result.append(record)
    return result


def analyze(source):
    if source.is_dir():
        labels = screen_labels(read_table(source / 'screen' / 'pairs.tsv', '\t'))
        return summarize(labels, regional_windows(source, labels))
    raise ValueError("Expected an FLT analysis directory")

def run(source, out):
    records = analyze(source)
    out.parent.mkdir(parents=True, exist_ok=True)
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(mode='w', newline='', encoding='utf-8',
                                         dir=out.parent, delete=False) as destination:
            temporary = Path(destination.name)
            writer = csv.DictWriter(destination, fieldnames=list(records[0]), delimiter='\t')
            writer.writeheader()
            writer.writerows(records)
        os.replace(temporary, out)
    finally:
        if temporary:
            temporary.unlink(missing_ok=True)
    return records


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', required=True, type=Path)
    parser.add_argument('--out', required=True, type=Path)
    args = parser.parse_args()
    observations = run(args.source, args.out)
    good = [r for r in observations if r['status'] == 'ok']
    print(f'{len(observations)} traits screened, {len(good)} estimable covering windows, '
          f'{sum(float(r["PP_H4"]) >= 0.8 for r in good)} with PP.H4 >= 0.8.')
