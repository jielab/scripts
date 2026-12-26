"""Check all link pairs against the active key without printing identifiers."""
from pathlib import Path
import argparse
import sys
import re
import multiprocessing as mp
from crypt_ID import LetterCipher
code = Path(__file__).resolve().parent

def init(key_file):
    global cipher
    cipher = LetterCipher(key_file.read_bytes())

def encode(x):
    y = cipher.encrypt(x)
    if cipher.decrypt(y) != x:
        raise ValueError('Round-trip failure')
    return y

def audit(root, key_file):
    tables = {}
    for p in sorted(root.glob('*.link')):
        with p.open('rb') as f:
            if next(f).strip() != b'original_id\tencrypted_id':
                raise ValueError(p.name)
            rows = {}
            for n, line in enumerate(f, 2):
                if not re.fullmatch(rb'[0-9]{7}\t[A-Z]{5}\r?\n?', line):
                    raise ValueError(f'{p.name} line {n}: invalid format')
                x, y = line.split()
                if x in rows:
                    raise ValueError(f'{p.name} line {n}: duplicate original')
                rows[x] = y
            if not rows:
                raise ValueError(p.name)
            tables[p.name] = rows
    expected = {Path(p).stem + '.link' if p.endswith('.gz') else p + '.link'
                for p in re.findall(r'--file-in [^ ]+/([^ /\n]+) --(?:column|file-out)', (code/'crypt_rap.sh').read_text())}
    if len(expected) != 16 or expected != tables.keys():
        raise ValueError('Unexpected link file set')
    ids = sorted(set().union(*(r.keys() for r in tables.values())))
    with mp.Pool(8, initializer=init, initargs=(key_file,)) as pool:
        correct = dict(zip(ids, pool.map(encode, ids, 2000)))
    if len(set(correct.values())) != len(ids):
        raise ValueError('Recomputed IDs are not unique')
    base = tables['pheno.tsv.link'].keys()
    withdrawals = tables['withdrawal.csv.link'].keys()
    errors = 0
    for name, rows in tables.items():
        bad = sum(correct[x] != y for x, y in rows.items())
        extra = rows.keys() - base
        errors += bad + len(extra - withdrawals)
        print(name, len(rows), 'outside_pheno', len(extra), 'mismatch', bad,
              'duplicate_codes', len(rows)-len(set(rows.values())))
    print('Distinct originals', len(ids), 'errors', errors)
    return tables, correct, errors

if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dir-in", type=Path, required=True, help="RAP source directory with phenotype links")
    p.add_argument("--key-file", type=Path, required=True)
    args = p.parse_args()
    if audit(args.dir_in, args.key_file)[2]:
        sys.exit('Mapping audit failed')
