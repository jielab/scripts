"""Check two-extra candidates against joint, indexed GRCh38 genotype records."""
import argparse
from collections import Counter
from contextlib import ExitStack
import json
import re
from pathlib import Path
import sys

import pandas as pd

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from allofus_shards import LENGTHS38
from shared import CHRS, POPS, stage, write

BASES = set('ACGT')
SITE = ['population','chrom','pos','ref','anchor','extra1','extra2','band']
GT = ['status','n_samples','called_diploids','AN','call_rate',
      'AC_A','AC_C','AC_G','AC_T','each_AC_ge2']
COUNTS = ['AC_'+b for b in 'ACGT']


def candidates(panels):
    parts=[]
    for panel in panels:
        x=pd.read_table(panel)
        if (x.duplicated(['population','chrom','pos']).any() or not set(x.population)<=set(POPS)
                or not x.extra_count.isin([0,1,2]).all()):
            raise ValueError(f'Invalid matched panel {panel}')
        for r in x[x.extra_count==2].itertuples():
            others=sorted(r.bases.split(','))
            if (len(others)!=2 or {r.ref,r.anchor,*others}!=BASES or r.chrom not in CHRS
                    or r.pos!=int(r.pos) or not 1<=r.pos<=LENGTHS38[r.chrom[3:]]):
                raise ValueError(f'Invalid two-extra case at {r.chrom}:{r.pos}')
            parts.append([r.population,r.chrom,int(r.pos),r.ref,r.anchor,*others,r.band])
    cases=pd.DataFrame(parts,columns=SITE)
    if (cases.duplicated(['population','chrom','pos']).any() or
            (not cases.empty and cases.groupby(['chrom','pos']).ref.nunique().max()>1)):
        raise ValueError('Candidate duplicated within population or inconsistent across panels')
    return cases


def file_pair(pattern,chrom):
    file=Path(pattern.format(chrom=chrom,n=chrom[3:])).expanduser().resolve()
    choices=[Path(str(file)+s) for s in ('.csi','.tbi')]
    index=next((p for p in choices if p.is_file()),None)
    return file,index


def gt_inputs(panels, pattern):
    """Present source/index identities. A newly available input invalidates a cached run."""
    paths=set()
    for chrom in candidates(panels).chrom.unique():
        file,index=file_pair(pattern,chrom)
        paths.update(p for p in (file,index) if p is not None and p.is_file())
    return sorted(paths)


def filter_pass(sample, has_ft):
    if not has_ft:
        return True
    ft=sample.get('FT')
    if isinstance(ft,(tuple,list)):
        ft=','.join(str(v) for v in ft)
    return ft=='PASS'


def evaluate(records,pos,ref,min_an,min_call_rate,min_gq):
    exact=[r for r in records if r.pos==pos]
    if not exact:
        return {'status':'overlap_only' if records else 'no_record_at_position'}
    if len(exact)!=len(records):
        return {'status':'overlapping_non_target_record'}
    if any(r.ref!=ref for r in exact):
        return {'status':'reference_mismatch'}
    if len(exact)>1:
        alleles=[r.alts or () for r in exact]
        split=all(len(v)==1 and v[0] in BASES-{ref} for v in alleles)
        unique=len({v[0] for v in alleles})==len(alleles) if split else False
        return {'status':'split_records' if split and unique else 'multiple_or_mixed_records'}
    record=exact[0]
    alt=record.alts or ()
    if not set(alt)<=BASES-{ref} or len(set(alt))!=len(alt):
        return {'status':'incompatible_alleles'}
    if len(alt)!=3:
        return {'status':'incomplete_ALT_set'}
    if set(record.filter.keys())!={'PASS'}:
        return {'status':'site_filter_not_PASS'}
    if not len(record.samples):
        return {'status':'sites_only_no_samples'}
    if 'GT' not in record.format:
        return {'status':'GT_format_absent'}
    counts=Counter()
    bases=(ref,*alt)
    n=len(record.samples)
    called=0
    for sample in record.samples.values():
        gt=sample.get('GT')
        if not gt or len(gt)!=2 or None in gt or not filter_pass(sample,'FT' in record.format):
            continue
        if any(not isinstance(i,int) or i not in range(4) for i in gt):
            return {'status':'invalid_genotype_index'}
        if min_gq:
            gq=sample.get('GQ')
            if gq is None or not gq>=min_gq:
                continue
        counts.update(bases[i] for i in gt)
        called+=1
    an=2*called
    rate=called/n
    if not an:
        status='no_eligible_called_genotypes'
    elif an<min_an or rate<min_call_rate:
        status='insufficient_callability'
    elif set(counts)==BASES:
        status='four_bases_in_joint_GT'
    else:
        status='fewer_than_four_in_called_GT'
    return dict(status=status,n_samples=n,called_diploids=called,AN=an,call_rate=rate,
        **{'AC_'+b:counts[b] for b in 'ACGT'},each_AC_ge2=(int(all(counts[b]>=2 for b in BASES))
                 if status in ('four_bases_in_joint_GT','fewer_than_four_in_called_GT') else None))


def conflicting_build(header,contig):
    for record in header.records:
        key=record.key.lower()
        if key=='contig':
            fields=dict(record.items())
            if fields.get('ID')!=contig:
                continue
            value=fields.get('assembly','')
        elif key in {'reference','assembly','build','genome_build'}:
            value=record.value
        else:
            continue
        if re.search(r'grch37|hg19|hs37d5|chm13|(?<![a-z0-9])(?:hs1|b37|37)(?![a-z0-9])',
                     str(value),re.IGNORECASE):
            return True
    return False


def query(cases,pattern,min_an,min_call_rate,min_gq):
    if cases.empty:
        return pd.DataFrame(columns=SITE+GT)
    out=[]
    with ExitStack() as stack:
        opened={}
        for chrom, group in cases.groupby('chrom'):
            file,index=file_pair(pattern,chrom)
            status=None
            if not file.is_file():
                status='missing_input_file'
            elif index is None:
                status='missing_index'
            else:
                import pysam
                if file not in opened:
                    opened[file]=stack.enter_context(pysam.VariantFile(str(file),index_filename=str(index)))
                vcf=opened[file]
                names=[c for c in (chrom,chrom[3:]) if c in vcf.header.contigs]
                if not names:
                    status='contig_absent'
                elif len(names)!=1:
                    status='ambiguous_contig_aliases'
                elif conflicting_build(vcf.header,names[0]):
                    status='GRCh38_header_conflict'
                elif vcf.header.contigs[names[0]].length!=LENGTHS38[chrom[3:]]:
                    status='GRCh38_contig_length_unverified'
            for (pos,ref),targets in group.groupby(['pos','ref']):
                if status:
                    evidence=dict(status=status)
                else:
                    records=list(vcf.fetch(names[0],int(pos)-1,int(pos)))
                    evidence=evaluate(records,pos,ref,min_an,min_call_rate,min_gq)
                out.extend({**r,**evidence} for r in targets.to_dict('records'))
    return pd.DataFrame(out,columns=SITE+GT)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--panels',nargs='+',required=True,type=Path)
    p.add_argument('--vcf-pattern',required=True,help='Sample-level indexed BCF or BGZF VCF; {chrom}=chr1, {n}=1')
    p.add_argument('--min-an',type=int,default=2)
    p.add_argument('--min-call-rate',type=float,default=0)
    p.add_argument('--min-gq',type=float,default=0)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    if a.min_an<2 or not 0<=a.min_call_rate<=1 or not 0<=a.min_gq<float('inf'):
        p.error('Invalid AN, call-rate or GQ threshold')
    frame=query(candidates(a.panels),a.vcf_pattern,a.min_an,a.min_call_rate,a.min_gq)
    union=frame.drop_duplicates(['chrom','pos']).assign(population='union')
    summary=(pd.concat([frame,union]).groupby(['population','status'],as_index=False)
             .agg(candidate_sites=('pos','size'), each_AC_ge2=('each_AC_ge2',lambda x:x.sum(min_count=1))))
    with stage(a.out) as out:
        write(frame,out/'gt_sites.tsv')
        write(summary,out/'gt_summary.tsv')
        (out/'settings.json').write_text(json.dumps(dict(vcf_pattern=a.vcf_pattern,panels=list(map(str,a.panels)),
            min_an=a.min_an,min_call_rate=a.min_call_rate,min_gq=a.min_gq,unique_candidates=len(union),
            confirmation='One exact-position PASS, four-nucleotide record on a GRCh38-length autosome. Count fully called diploid GTs, requiring PASS when genotype FT is present. Report each-AC>=2 sensitivity.',
            sampling='All VCF samples; population describes candidate discovery only. Overlap with discovery, release identity, and measured versus imputed genotype origin must be established from source metadata.',
            missing='Unreported, split, incompatible, unresolved or uncallable loci give no negative replication evidence.'
        ),indent=2)+'\n')


if __name__=='__main__':
    main()
