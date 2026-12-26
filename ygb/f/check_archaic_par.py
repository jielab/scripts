#!/usr/bin/env python3
"""Read-only QC for GU chrXY (physical X). Python 3.8+, no third-party imports.
Count GRCh37 and GRCh38 PAR records independently. Verify accounting by PAR,
then report per-callset coverage before any user-specific DP/GQ thresholds.
"""
import argparse
from collections import Counter
import gzip
from pathlib import Path
import sys

PAR={37:((60001,2699520),(154931044,155260560)),38:((10001,2781479),(155701383,156030895))}
SAMPLES=('Altai','Altai.2013','Chagyr','Denisova.2013','Denisova25','Denisova3','Goyet','Vindija')

def require(test,msg):
    if not test: raise ValueError(msg)

def region(build,pos):
    (l,r),(a,b)=PAR[build]
    if l<=pos<=r:return 'PAR1'
    if a<=pos<=b:return 'PAR2'
    raise ValueError(f'GRCh{build} X:{pos} outside both PARs')

def is_x(s):
    return s in ('X','chrX','23','chr23')

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--root',type=Path,default=Path('/work/sph-huangj/data/gen/archaic'))
    ap.add_argument('--qc38',type=Path,default=Path('/work/sph-huangj/analysis/gu/0.split_archaic/qc/38'))
    a=ap.parse_args()
    counts=Counter()
    rejected=Counter()
    calls=Counter()
    for build in (37,38):
        path=a.root/str(build)/'vcf/chrXY.vcf.gz'
        last=0
        with gzip.open(path,'rt') as f:
            for line in f:
                if line.startswith('#CHROM'):break
            else:raise ValueError('Missing VCF header '+str(path))
            require(tuple(line.rstrip().split('\t')[9:])==SAMPLES,'Unexpected sample order in '+str(path))
            for line in f:
                fields=line.rstrip('\r\n').split('\t')
                if len(fields)!=17 or not is_x(fields[0]):raise ValueError(f'Unexpected chrXY record in {path}')
                pos=int(fields[1])
                if pos<last:raise ValueError(f'Unsorted chrXY at {pos}')
                last=pos
                k=region(build,pos)
                counts[build,k]+=1
                if build==37:continue
                if region(38,pos+len(fields[3])-1)!=k:raise ValueError('REF crosses a PAR boundary')
                if fields[8] not in ('GT:DP:GQ:FT:SP','GT:DP:GQ:FT:SP:SRC'):
                    raise ValueError('Unexpected FORMAT '+fields[8])
                for i in range(8):
                    gt,dp,gq,ft,sp=fields[i+9].split(':',5)[:5]
                    if sp=='0':
                        if gt not in ('.','./.','.|.'):raise ValueError('GT present at SP=0')
                        continue
                    if sp!='1':raise ValueError('Unexpected SP '+sp)
                    calls[k,i,'present']+=1
                    if '.' in gt:continue
                    calls[k,i,'called']+=1
                    if ft=='PASS':calls[k,i,'pass']+=1
                    elif ft=='.':calls[k,i,'unfiltered']+=1
    with gzip.open(a.qc38/'chrXY.rejected.tsv.gz','rt') as f:
        require(next(f).strip().split()==['CHROM37','POS37','REF37','ALT37','REASON'],'Wrong reject header')
        for line in f:
            c,pos,ref,alt,reason=line.split()
            require(is_x(c),'Wrong reject contig')
            rejected[region(37,int(pos)),reason]+=1
    print('REGION','INPUT37','KEPT38','REJECTED','KEPT_PCT','REASONS',sep='\t')
    for k in ('PAR1','PAR2'):
        n,m=counts[37,k],counts[38,k]
        reasons={reason:t for (reg,reason),t in rejected.items() if reg==k}
        r=sum(reasons.values())
        require(n>0 and m>0 and n==m+r,k+' accounting failure or empty partition')
        print(k,n,m,r,f'{100*m/n:.5f}',','.join(f'{x}={t}' for x,t in sorted(reasons.items())) or '-',sep='\t')
    print('REGION','SAMPLE','ROWS38','SP1','CALLED_GT','CALLED_FT_PASS','CALLED_FT_DOT','CALLED_FT_FAILED',sep='\t')
    for k in ('PAR1','PAR2'):
        for i,label in enumerate(SAMPLES):
            n,t,p,u=[calls[k,i,j] for j in ('present','called','pass','unfiltered')]
            print(k,label,counts[38,k],n,t,p,u,t-p-u,sep='\t')
    print('PASS: PAR accounting and GRCh38 PAR spans',file=sys.stderr)

if __name__=='__main__':
    try:main()
    except (OSError,ValueError,EOFError,StopIteration) as exc:sys.exit('ERROR '+str(exc))
