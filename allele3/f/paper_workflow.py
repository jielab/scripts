"""Build writing materials from current analysis products or a completed paper archive."""
import contextlib
import csv
import hashlib
import os
from pathlib import Path
import shutil
import sys
import tempfile
from types import SimpleNamespace

import pandas as pd

import paper
from integrated_modules import HERE, POPS, locked, load, publish, recover

FIGURES = { 'Fig1':'Multi-ALT spectrum and genomic distribution', 'Fig2':'Population structure and ancient genome analyses',
            'Fig3':'Extra-allele occurrence by anchor frequency', 'Fig4':'Functional similarity and external calibration',
            'Fig5':'One versus two extra alleles and substitution sensitivity',
            'FigS1':'Sensitivity to allele count and frequency thresholds', 'FigS2':'Regional models and chromosome deletions',
            'FigS3':'Unadjusted single- and double-extra rates', 'FigS4':'Double-extra counts by substitution',
            'FigS5':'Calibration coverage and precision', 'FigS6':'Weak-ALT pair distances',
            'FigS7':'ERV enrichment in native and shared site universes'}
BASE = ('Fig1','Fig2','Fig3','Fig4','FigS1','FigS2')
EXT = ('.pdf','.png','.out.xlsx')


def baseline(tables):
    return all((tables/'submission'/(fig+ext)).is_file() for fig in BASE for ext in EXT)


def collect_ng(a, results, stage):
    sys.path.insert(0,str(HERE/'hypotheses'))
    from figure_set import archive, figures, supplemental
    from followup import collect
    main=a.out/'main'
    if not baseline(main):
        raise FileNotFoundError('The full each-stage figure set is missing from '+str(main/'submission')+
                                '. See paper/main/Figure_index.tsv and the each-stage log.')
    dest=stage/'tables'
    dest.mkdir()
    ledger=[]
    gallery=dict(FIGURES)
    sampling=None
    def copy(src, target):
        target.parent.mkdir(parents=True,exist_ok=True)
        shutil.copy2(src,target)
        digest=hashlib.sha256()
        with target.open('rb') as handle:
            for block in iter(lambda:handle.read(1<<20),b''): digest.update(block)
        ledger.append((str(target.relative_to(stage)),str(src),digest.hexdigest()))
    for fig in BASE:
        for ext in EXT:
            copy(main/'submission'/(fig+ext),stage/(fig+ext))
    for file in sorted((main/'submission/source_data').glob('*.tsv')):
        copy(file,stage/'source_data'/file.name)
    for file in sorted(main.glob('*.tsv')):
        copy(file,dest/'each'/file.name)
    for pop in POPS:
        for file in sorted((main/'cross_cohort'/pop).glob('*.tsv')):
            copy(file,dest/'cross_cohort'/pop/file.name)
    stats=[]
    hyp=results/'hypotheses'
    args=SimpleNamespace(dose_results=None,signed_results=None,matched_results=[])
    if hyp.is_dir():
        status=hyp/'status.tsv'
        if not status.is_file():
            raise ValueError('Hypothesis run incomplete: '+str(status))
        copy(status,dest/'hypotheses/status.tsv')
        for row in pd.read_table(status,keep_default_na=False).itertuples():
            stats.append([row.module,row.status,row.reason])
            if row.status not in ('complete','reused'): continue
            folder=hyp/row.module
            if row.module=='dose': args.dose_results=folder
            if row.module=='signed' and pd.read_table(folder/'signed_estimates.tsv').complete.gt(0).any(): args.signed_results=folder
            if row.module.startswith('matched_'): args.matched_results.append(folder)
            for file in sorted(folder.glob('*.tsv')):
                # Large individual site tables stay in main. The paper uses aggregate estimates.
                if file.name not in ('profiles.tsv','matched_panel.tsv','signed_sites.tsv','site_audit.tsv','profile_coverage.tsv'):
                    copy(file,dest/'hypotheses'/row.module/file.name)
    else:
        stats.append(['hypotheses','unavailable','No completed hypotheses module supplied'])
    poproot=results/'population'
    if (poproot/'complete.json').is_file():
        meta=load(poproot/'complete.json')
        if meta['status'] not in ('complete','no_eligible_sites'): raise ValueError('Unfinished population calibration')
        for file in ('complete.json','sampling.tsv','chromosome_counts.tsv','eligibility.tsv'):
            copy(poproot/file,dest/'population'/file)
        sampling=pd.read_table(poproot/'sampling.tsv')
        stats.append(['population',meta['status'],'AC cap '+str(meta['max_ac'])+', '+str(len(meta['chromosomes']))+' chromosomes'])
    else:
        stats.append(['population','unavailable','No completed sampling calibration supplied'])
    data=archive(main)
    extra,_=collect(args,main)
    figures(data,stage,extra)
    gallery.update(supplemental(stage,extra,sampling))
    for key,frame in {**data,**extra}.items():
        frame.to_csv(dest/(key+'.tsv'),sep='\t',index=False,na_rep='NA')
    pd.DataFrame(stats,columns=['module','status','detail']).to_csv(stage/'availability.tsv',sep='\t',index=False)
    pd.DataFrame(ledger,columns=['output','source','sha256']).to_csv(stage/'source_files.tsv',sep='\t',index=False)
    table_index=[]
    for path in sorted(dest.rglob('*.tsv')):
        with path.open() as handle:
            header=next(csv.reader(handle,delimiter='\t'))
        table_index.append([str(path.relative_to(stage)),', '.join(header)])
    pd.DataFrame(table_index,columns=['table','columns']).to_csv(stage/'Table_index.tsv',sep='\t',index=False)
    pd.DataFrame(gallery.items(),columns=['figure','subject']).to_csv(stage/'Figure_index.tsv',sep='\t',index=False)
    lines=['# Allele3 results','', '## Occurrence of additional alleles','',
           'Balanced (40–50%) minus low (1–5%) anchor MAF, standardized reports per 100,000 anchors.','',
           '|Population|Extra alleles|Low|Balanced|Difference|','|---|---|---:|---:|---:|']
    for r in data['components'].itertuples():
        lines.append(f'|{r.population}|{r.outcome}|{r.low:.3f}|{r.balanced:.3f}|{r.difference:.3f}|')
    lines+=['','## Functional comparison','',
            'Fig4 contains score-based comparisons. The signed four-base comparison in Fig5 requires observed prediction coverage.',
            'See availability.tsv for coverage of the requested analyses and tables/ for estimates, denominators and intervals.',
            '', '## Figure data','', 'Each figure has PDF, PNG and source XLSX files. Table_index.tsv lists the numerical tables.']
    if 'signed' in extra:
        lines+=['','## Extra-to-anchor versus extra-to-REF distance','',
                'Positive distance differences favor the anchor ALT. Intervals use chromosome deletion.','',
                '|Population|Metric|Estimate|95% interval|Complete / targeted|',
                '|---|---|---:|---:|---:|']
        e=extra['signed']
        def show(value): return f'{value:.4g}' if pd.notna(value) else 'NE'
        for r in e[e.metric.isin(['extra_anchor_advantage','excess_advantage_over_context_null'])].itertuples():
            lines.append(f'|{r.population}|{r.metric}|{show(r.estimate)}|{show(r.ci_low)} to {show(r.ci_high)}|{r.complete} / {r.targets}|')
    (stage/'RESULTS.md').write_text('\n'.join(lines)+'\n')
    (stage/'.allele3-ng').write_text('v1\n')
    for fig in gallery:
        for ext in EXT:
            if not (stage/(fig+ext)).stat().st_size: raise ValueError('Empty product: '+fig+ext)


def main(action,argv):
    a=paper.options(argv)
    if a.out.resolve()!=(a.analysis_root/'paper').resolve():
        raise ValueError('Paper products belong inside analysis/allele3/paper')
    results=(a.result_root or Path(os.environ.get('ALLELE_RESULT_ROOT',a.analysis_root/'main'))).resolve()
    cross=a.cross_cohort_root or results/'cross_cohort'
    a.out.mkdir(parents=True,exist_ok=True)
    with locked(a.out/'qc/workflow.lock'), contextlib.ExitStack() as locks:
        if results.exists():
            for name in ('hypotheses','cross_cohort','population'):
                guard=results/('.'+name+'.lock')
                if guard.exists(): locks.enter_context(locked(guard,shared=True))
        if action in ('each','run'):
            _,sources,_=paper.discover(a)
            archived=baseline(a.out/'main')
            if archived and not any(s.root.is_dir() for s in sources.values()):
                print('[each] Using completed paper/main archive',flush=True)
            else:
                paper.main([*argv,'--cross-cohort-root',str(cross)])
        if action in ('ng','run'):
            dest=a.out/'ng'
            with locked(a.out/'qc/paper.lock'):
                recover(dest)
                with tempfile.TemporaryDirectory(dir=a.out/'tmp') as scratch:
                    if dest.exists() and any(dest.iterdir()) and not (dest/'.allele3-ng').is_file():
                        raise ValueError('Existing paper/ng lacks an allele3 output marker: '+str(dest))
                    stage=Path(scratch)/'ng'
                    stage.mkdir()
                    collect_ng(a,results,stage)
                    publish(stage,dest)
            count=sum(1 for _ in dest.glob('FigS*.pdf'))
            print(f'[ng] 5 main figures, {count} supplementary figures, source data and tables: {dest}',flush=True)


if __name__=='__main__':
    main(sys.argv[1],sys.argv[2:])
