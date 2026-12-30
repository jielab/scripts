#!/usr/bin/env python3
"""Cross-trait BRICS report. No participant-level files are read or copied by this report."""
from contextlib import ExitStack
from pathlib import Path
import argparse,hashlib,json,os,sys,subprocess,tempfile,zipfile
import pandas as pd
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'f'))
from file_lock import file_lock
from core2 import stamp
from graphic import TRAITS,report
from tables import tables
from exhibits import write

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def controls_index(root,t):
    home=root/'main'/t
    m=json.loads(report(root,t,'provenance.json').read_text())
    if m['analysis']!='all' or m['trait']!=t:raise ValueError('Missing joint controls for '+t)
    if not {'cohort','single.stack','single.blocks','abm'}<=set(m['input_stage_signatures']):raise ValueError('Incomplete ancestry of the model fit for '+t)
    for k,h in m['input_stage_signatures'].items():
        st=json.loads((home/'state'/(k+'.json')).read_text())
        if hashlib.sha256(json.dumps(st,sort_keys=True,default=str).encode()).hexdigest()!=h:
            raise ValueError(f'Stale controls for {t}/{k}. Run brics.sh run')
    a=root/'locus_ablation'/t/'train_ranked'
    meta=json.loads((a/'index.json').read_text())
    if meta['stack_state']!=stamp(home/'state/single.stack.json') or not all((a/v).is_file() for v in meta['results']):
        raise ValueError(f'Stale or incomplete refits for {t}')
    if (root/'paper'/t/'index.tsv').stat().st_mtime_ns < (home/'state/single.stack.json').stat().st_mtime_ns:
        raise ValueError('Stale workbooks for '+t)
def insert(out,draft):
    src=out/'source_data'
    lines=['BRICS numerical results','Historical draft. Pending estimates are unavailable.' if draft else 'Current integrated run. Reconcile the manuscript text with these tables before use.']
    import prsformer_summary
    lines+=['','PRSformer | comparator minus PRSformer, paired 95% family bootstrap intervals']
    text=prsformer_summary.lines(src)
    lines+=text+['']
    print('[PRSformer] '+ ' \n'.join(text),flush=True)
    for v in pd.read_csv(src/'map_retention.csv').itertuples():
        lines.append(f'{v.trait} | mean contiguous-control gain / consensus gain = {100*v.retained_gain:.2f}% ({v.metric})')
    lines+=['','Paired refits and relative retention', (out/'tables/TableS5.csv').read_text()]
    for v in pd.read_csv(src/'Figure3.csv').query("scenario=='drop_top10'").itertuples():
        lines.append(f'{v.trait} | gain after excluding ten blocks = {v.gain:+.6f} | fraction of gain retained = {v.retention:.1%}')
    if not draft:
        lines+=['','Physical contiguity | positive differences favour contiguous groups']
        d=pd.read_csv(src/'contiguous_vs_dispersed.csv')
        for v in d.query("stratum=='ALL' and metric in ['predictive_R2','AUROC']").itertuples():
            lines.append(f'{v.trait} | seed {v.seed} | {v.metric} | {v.contiguous_minus_dispersed:+.6f} ({v.low:+.6f}, {v.high:+.6f})')
        lines+=['','Refits | performance gain and gain minus intact, with family intervals']
        lines.append(pd.read_csv(src/'ablation_contrasts.csv').query("ancestry=='ALL'").to_csv(index=False))
        lines+=['','TEST ensembles | positive gain favours averaged predictions']
        lines.append(pd.read_csv(src/'map.ensemble.csv').query("stratum=='ALL'").to_csv(index=False))
        lines+=['','High-error AUROC for spread between control maps and paired comparisons']
        spread=pd.read_csv(src/'predictability.discrimination.csv').query("score=='map_sd' and stratum=='ALL'")
        if set(spread.trait)!=set(TRAITS):raise ValueError('Missing dispersion control. Re-run the integrated controls.')
        lines.append(spread.to_csv(index=False))
        lines+=['','Upper tails, TEST roster and evaluable subset']
        lines.append(pd.read_csv(src/'map.thresholds.csv').query("scope!='all_roster'").to_csv(index=False))
    (out/'results_to_insert.txt').write_text('\n'.join(lines)+'\n')
def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--root',type=Path,required=True);cli.add_argument('--out',type=Path)
    cli.add_argument('--draft',action='store_true',help='Historical snapshots only. Never requested by the two production commands.')
    a=cli.parse_args();root=a.root.resolve()
    dest=(a.out or root/'paper'/('BRICS_draft' if a.draft else 'BRICS')).resolve()
    dest.parent.mkdir(parents=True,exist_ok=True)
    with ExitStack() as locks:
        locks.enter_context(file_lock(dest.parent/'.publication.lock'))
        if not a.draft:
            for t in TRAITS:
                h=root/'main'/t
                for path in [h/'state/paper.lock',root/'controls'/t/'.controls.lock',h/'locus_ablation/run.lock',h/'state/single.stack.lock']:
                    locks.enter_context(file_lock(path,exclusive=False))
                controls_index(root,t)
        with tempfile.TemporaryDirectory(dir=dest.parent,prefix='.render-') as tmp:
            out=Path(tmp)
            subprocess.run([sys.executable,str(HERE/'panels.py'),'--paper',str(root/'paper'),'--out',str(out)]+(['--draft'] if a.draft else []),check=True)
            tables(root,out,a.draft);insert(out,a.draft);write(out)
            if len(list(out.glob('Figure*.pdf')))!=15 or len(list((out/'tables').glob('*.csv')))!=12:
                raise RuntimeError('Publication manifest is incomplete')
            if not a.draft and any('[Pending]' in p.read_text() for p in (out/'tables').glob('*.csv')):
                raise RuntimeError('Unresolved manuscript tables')
            used=[f for t in TRAITS for f in (root/'paper'/t).glob('Fig*.out.xlsx')]
            for t in TRAITS:
                used.extend(report(root,t,n) for n in pd.read_csv(root/'controls'/t/'index.tsv',sep='\t').filename)
                from evidence import folder
                used.extend(folder(root,t,a.draft).glob('*.tsv'))
                used.append(folder(root,t,a.draft)/'index.json')
                if a.draft:used.extend((root/'controls'/t).glob('maps/*/seed-*/boundary_overlap.tsv'))
            if a.draft:used.extend((root/'observed').glob('*.csv'))
            pd.DataFrame([dict(source=str(p.relative_to(root)),sha256=sha(p)) for p in used if p.is_file()]).to_csv(out/'input_checksums.csv',index=False)
            files=sorted(p for p in out.rglob('*') if p.is_file())
            pd.DataFrame([dict(file=str(p.relative_to(out)),sha256=sha(p),draft=a.draft) for p in files]).to_csv(out/'index.tsv',sep='\t',index=False)
            dest.mkdir(exist_ok=True)
            (dest/'index.tsv').unlink(missing_ok=True)
            for f in [*files,out/'index.tsv']:
                p=dest/f.relative_to(out);p.parent.mkdir(exist_ok=True,parents=True);os.replace(f,p)
            with zipfile.ZipFile(out/'report.zip','w',compression=zipfile.ZIP_DEFLATED) as z:
                for f in [*files,out/'index.tsv']:
                    rel=f.relative_to(out);z.write(dest/rel,rel)
            os.replace(out/'report.zip',dest/'brics_Aggregates.zip')
    print('[BRICS] '+str(dest/'brics_Aggregates.zip'))
if __name__=='__main__': main()
