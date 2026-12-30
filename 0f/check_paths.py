#!/usr/bin/env python3
"""Check selected projects' default input inventory, without reading large files.

This inventory covers default source roots and key references. Each scientific
module additionally validates its selected traits, samples and complete inputs.
"""
import argparse
import json
import os
from pathlib import Path
from trait_runner import TRAITS, csv
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--project',choices=['all','allele3','brics','gu','gwas','ld','le8','metag'],default='all')
p.add_argument('--chr',default='1-22',help='autosome (=1-22), X (non-PAR), XY (PAR), comma/range syntax')
p.add_argument('--pgs',type=csv,default=TRAITS,help="LE8 score labels (CSV)")
p.add_argument('--pgs-format',choices=('csx','cojo','top'),default='csx')
p.add_argument('--dir-pgs',type=Path,help="exact method directory")
p.add_argument('--json',action='store_true')
a=p.parse_args()
from chromosome_selection import select
try:
 chroms=select(a.chr)
except ValueError as exc:
 p.error(str(exc))
roots={k:Path(os.environ[k]) for k in ('DIR_DAT','DIR_BIG','DIR_TMP','DIR_GEN','DIR_ANNOT','DIR_GWAS','DIR_LD','DIR_YGB','DIR_FILES','DIR_METAG')}
rows=[]
def check(project,*alternatives):
 if a.project not in ('all',project):return
 paths=list(map(Path,alternatives));ok=any(x.is_dir() or (x.is_file() and x.stat().st_size>0) for x in paths)
 rows.append(dict(project=project,present=ok,expected=[str(x) for x in paths]))
for c in dict.fromkeys(chroms):
 for project,dataset,build in [('ld','1kg','38'),('gu','1kg','38')]:
  prefix=roots['DIR_GEN']/dataset/build/'pfile'/f'chr{c}'
  for ext in ('.pgen','.psam'):check(project,str(prefix)+ext)
  check(project,str(prefix)+'.pvar.zst',str(prefix)+'.pvar')
 check('gu',roots['DIR_GEN']/'archaic/38/vcf'/f'chr{c}.vcf.gz')
check('ld',roots['DIR_GEN']/'1kg/38/samples.txt')
check('allele3',roots['DIR_ANNOT']/'gnomad/38/sites')
check('allele3',roots['DIR_GEN']/'1hgp/38/fasta/GRCH38.fasta.gz')
check('brics',roots['DIR_YGB']/'Rdata/all.rds')
check('brics',roots['DIR_FILES']/'DiscoDivas/med.g1000.4pop.tsv')
check('brics',roots['DIR_FILES']/'DiscoDivas/g1k_hm3_maf5_woamb_wolr.pca.weight')
check('brics',roots['DIR_LD']/'csx/snpinfo_mult_1kg_hm3')
check('brics',roots['DIR_GWAS']/'main/common')
check('gwas',roots['DIR_YGB']/'ygb.phe')
check('gwas',roots['DIR_YGB']/'common/snp.lst')
check('le8',*(d/('all'+ext) for d in (roots['DIR_YGB']/'Rdata',roots['DIR_YGB'])
              for ext in ('.rds','.tsv.gz','.tsv')))
pgs_dir=a.dir_pgs or Path(os.environ.get('DIR_PGS',roots['DIR_GEN']/'ygb/38/pgs'))/a.pgs_format
for label in a.pgs:
 check('le8',pgs_dir/f'{label}.{a.pgs_format}.pgs')
check('metag',Path(os.environ['METAG_REFERENCE_RAW']))
check('metag',Path(os.environ['METAG_READS_RAW']))
if a.json:print(json.dumps({'roots':{k:str(v) for k,v in roots.items()},'checks':rows},indent=2))
else:
 for r in rows: print(('present ' if r['present'] else 'missing ')+ ' OR '.join(r['expected']) + ' ['+r['project']+']')
 print('Inventory covers default roots; run the selected module preflight for trait/sample-specific checks.')
raise SystemExit(2 if any(not x['present'] for x in rows) else 0)
