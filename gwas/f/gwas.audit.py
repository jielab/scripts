#!/usr/bin/env python3
"""Validate REGENIE sample-sex metadata and chrX labels without reading genotypes."""
from __future__ import annotations

# Gwas.audit
import argparse
from collections import Counter
import json
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "0f"))
from chromosome_selection import segment


def phenotype_keys(path):
    with open(path) as stream:
        header = stream.readline().split()
        fi, ii = header.index('FID'), header.index('IID')
        return {(row[fi], row[ii]) for line in stream if (row := line.split())}


def sample_sexes(path, fam=False):
    result = {}
    with open(path) as stream:
        if fam:
            rows = stream
            fi, ii, si = 0, 1, 4
        else:
            header = stream.readline().split()
            header = [x.lstrip('#') for x in header]
            if 'IID' not in header or 'SEX' not in header:
                raise ValueError('chrX PSAM must contain IID and SEX (PLINK: 1=male, 2=female)')
            fi = header.index('FID') if 'FID' in header else None
            ii, si = header.index('IID'), header.index('SEX')
            rows = stream
        for line in rows:
            row = line.split()
            if not row:
                continue
            key = (row[fi] if fi is not None else '0', row[ii])
            if key in result:
                raise ValueError('Duplicate sample keys in genotype metadata')
            result[key] = row[si]
    return result


def audit(phe, fam, psam=None, pvar=None, build='38', sex='all', keep=None):
    if build != '38':
        raise ValueError('GRCh38 genotypes required')
    selected = phenotype_keys(phe)
    if keep:
        allowed = set()
        with open(keep) as stream:
            for line in stream:
                row = line.split()
                if not row or row[0].lstrip('#') in ('FID', 'IID'):
                    continue
                if len(row) != 2:
                    raise ValueError('REGENIE --keep audit requires two columns: FID IID')
                allowed.add(tuple(row))
        selected &= allowed
    typed = sample_sexes(fam, fam=True)
    typed_selected = selected & typed.keys()
    if not typed_selected:
        raise ValueError('No phenotype samples match the Step 1 FAM')
    xsex = sample_sexes(psam) if psam else None
    candidates = typed_selected & xsex.keys() if xsex is not None else typed_selected
    if not candidates:
        raise ValueError('No complete-case samples overlap Step 1 and chrX')
    if psam or sex != 'all':
        unknown = sum(typed[k] not in ('1', '2') or (xsex is not None and xsex[k] not in ('1', '2')) for k in candidates)
        if unknown:
            raise ValueError(f'{unknown} candidate samples have unknown/non-PLINK sex; fix FAM/PSAM metadata explicitly')
        mismatches = sum(typed[k] != xsex[k] for k in candidates) if xsex is not None else 0
        if mismatches:
            raise ValueError(f'{mismatches} candidate samples have discordant sex in Step 1 FAM and chrX PSAM')
    if sex != 'all':
        code = '1' if sex == 'male' else '2'
        candidates = {k for k in candidates if typed[k] == code}
    if not candidates:
        raise ValueError('No analysis samples remain after the requested genotype-sex filter')
    result = {'build': build, 'sex_subset': sex, 'phenotype_complete_cases': len(selected),
              'step1_overlap': len(typed_selected), 'audited_overlap': len(candidates),
              'sex_counts': dict(Counter(typed[k] for k in candidates)),
              'genotype_encoding_checked': False,
              'dosage_model': 'REGENIE default: male non-PAR X on 0-2 scale; no recoding'}
    if pvar:
        last = 156040895
        labels, regions = Counter(), Counter()
        unmapped_positions = 0
        with open(pvar) as stream:
            for line in stream:
                if line.startswith('##'):
                    continue
                if line.startswith('#'):
                    header = line.split()
                    ci, pi = header.index('#CHROM'), header.index('POS')
                    break
            else:
                raise ValueError('Missing PVAR #CHROM/POS header')
            for line in stream:
                if not line.strip():
                    continue
                row = line.split(); chrom = row[ci].upper(); pos = int(row[pi])
                if chrom not in ('X', '23'):
                    raise ValueError('chrX PVAR requires non-PAR X only. Store PAR1 and PAR2 in chrXY.')
                # A position-only input may have negative coordinates. Independent
                # YGB GRCh38 PFILEs instead omit rejected mappings altogether.
                if pos == -1:
                    unmapped_positions += 1
                    continue
                if not 0 < pos <= last:
                    raise ValueError('chrX position outside the selected genome-build chromosome length')
                if segment(build, pos) != "X":
                    raise ValueError(f"PAR position {pos} in chrX. Split X and XY for GRCh{build}.")
                region = 'nonPAR'
                labels[chrom] += 1; regions[region] += 1
        if not labels:
            raise ValueError('No chrX variants found')
        result.update(chromosome_labels=dict(labels), regions=dict(regions), par_option='b'+build,
                      excluded_unmapped_positions=unmapped_positions)
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--phe', required=True); p.add_argument('--fam', required=True)
    p.add_argument('--psam'); p.add_argument('--pvar'); p.add_argument('--keep')
    p.add_argument('--build', choices=['38'], default='38')
    p.add_argument('--sex', choices=['all','male','female'], default='all')
    p.add_argument('--output', required=True)
    a = p.parse_args()
    if bool(a.psam) != bool(a.pvar): p.error('--psam and --pvar must be supplied together')
    report = audit(a.phe, a.fam, a.psam, a.pvar, a.build, a.sex, a.keep)
    Path(a.output).write_text(json.dumps(report, indent=2)+'\n')
    print(f'Genotype metadata audit passed: {report["audited_overlap"]} samples; sex={a.sex}; build={a.build}')


# Restrict REGENIE's allocated sample rows to the prepared complete cases.
import os
import tempfile


def write_keep(phenotype, output, keep=None):
    allowed = None
    if keep:
        allowed = set()
        with open(keep) as stream:
            for line in stream:
                row = line.split()
                if not row or [x.lstrip('#') for x in row] == ['FID', 'IID']:
                    continue
                if len(row) != 2:
                    raise ValueError('REGENIE --keep requires two columns: FID IID')
                allowed.add(tuple(row))
    selected, seen = [], set()
    with open(phenotype) as stream:
        header = stream.readline().split()
        fi, ii = header.index('FID'), header.index('IID')
        for line in stream:
            row = line.split()
            if not row:
                continue
            if len(row) != len(header):
                raise ValueError('Malformed prepared phenotype row')
            key = row[fi], row[ii]
            if key in seen:
                raise ValueError('Duplicate prepared phenotype sample')
            seen.add(key)
            if allowed is None or key in allowed:
                selected.append(key)
    if not selected:
        raise ValueError('No complete-case samples remain after --keep intersection')
    output = Path(output)
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(mode='w', dir=output.parent, delete=False) as stream:
            temporary = stream.name
            for fid, iid in selected:
                stream.write(f'{fid}\t{iid}\n')
        os.replace(temporary, output)
    finally:
        if temporary and os.path.exists(temporary):
            os.unlink(temporary)
    return len(selected)


if __name__ == "__main__":
    import sys
    if sys.argv[1:2] == ["gwas.keep"]:
        del sys.argv[1]
        parser = argparse.ArgumentParser(description="Restrict REGENIE's allocated sample rows to the prepared complete cases.")
        parser.add_argument('--phe', required=True)
        parser.add_argument('--out', required=True)
        parser.add_argument('--keep')
        args = parser.parse_args()
        print(f'REGENIE complete-case keep: {write_keep(args.phe, args.out, args.keep)} samples')
    else:
        main()
