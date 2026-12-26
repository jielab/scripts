"""Read-only full row check against the per-file links. Run check_links.py first."""
from pathlib import Path
import argparse, gzip, multiprocessing, sys, csv

def verify(task):
    link, output = task
    name = link.name[:-5]
    if name.endswith(('.tab','.tsv')):
        name += '.gz'
    src, dst = link.parent/name, output/name
    opener = gzip.open if name.endswith('.gz') else open
    sep = b' ' if name=='ygb_rel.dat' else b'\t'
    with link.open('rb') as f:
        if next(f).strip()!=b'original_id\tencrypted_id':
            raise ValueError(link.name)
        mapping = dict(line.split() for line in f)
    rows = errors = cells = first = 0
    with opener(src,'rb') as a, opener(dst,'rb') as b:
        if name!='withdrawal.csv':
            header=next(a)
            if header!=next(b):
                raise ValueError('Header mismatch '+name)
            n=2 if name=='ygb_rel.dat' else header.strip().split(sep).index(b'eid')+1
        else:
            n=1
        for x,y in zip(a,b,strict=True):
            rows+=1
            if n==1:
                old=x[:7]
                if old in mapping:
                    cells+=1
                    if y[:5]==mapping[old] and x[7:]==y[5:] and x[7:8] in (b'',b'\t',b'-',b'\n',b'\r'):
                        continue
            fields=x.rstrip(b'\r\n').split(sep,n)
            ok=len(fields)>=n
            checked=0
            for i,value in enumerate(fields[:n]):
                if not value or (value.startswith(b'-') and value[1:].isdigit()):
                    continue
                key=value if sep==b' ' else value.partition(b'-')[0]
                if key not in mapping:
                    ok=False
                    break
                fields[i]=mapping[key]+value[len(key):]
                checked+=1
            if n!=1 or x[:7] not in mapping:
                cells+=checked
            if not ok or sep.join(fields)+x[len(x.rstrip(b'\r\n')):]!=y:
                errors+=1
                if not first: first=rows
    return name,rows,cells,errors,first

if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dir-in", type=Path, required=True, help="Original RAP files and phenotype links")
    parser.add_argument("--dir-out", type=Path, required=True, help="Directory containing coded RAP files to compare")
    parser.add_argument("--skip-pheno", action="store_true")
    args = parser.parse_args()
    root, skip = args.dir_in, args.skip_pheno
    links=[p for p in root.glob('*.link') if not skip or p.name!='pheno.tsv.link']
    if len(links)!=16-int(skip):
        sys.exit('Unexpected number of links')
    links.sort(key=lambda p:p.stat().st_size,reverse=True)
    links.sort(key=lambda p:not p.name.startswith(('gp_scripts','gp_clinical','pheno','prot')))
    results=[]
    with multiprocessing.Pool(6) as pool:
        for result in pool.imap_unordered(verify,((p, args.dir_out) for p in links)):
            results.append(result)
    w = csv.writer(sys.stdout, delimiter='\t', lineterminator='\n')
    w.writerow(['file','data_rows','id_cells','different_rows','first_bad_data_row'])
    w.writerows(sorted(results))
    print('Totals',*[sum(r[i] for r in results) for i in (1,2,3)], file=sys.stderr)
    sys.exit(int(any(r[3] for r in results)))
