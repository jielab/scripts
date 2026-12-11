#!/usr/bin/env python3
import argparse, concurrent.futures, datetime, json, os, re, shutil, sys, tempfile, uuid
from pathlib import Path

# Prefer the installed Word writer; retain an offline fallback for isolated workers.
from importlib.util import find_spec
if find_spec("docx") is None:
    sys.path.insert(0, str(Path(__file__).resolve().parent / "vendor/word"))

import pandas as pd
from sources import HERE,archived,from_workbook,live
def sweet_summary(d, folder):
    meta=json.loads((folder/'provenance.json').read_text())
    d.add_heading("Sweetened and unsweetened preparations",2)
    d.add_paragraph("Cohort definition: "+(meta.get("definition") or meta["status"]))
    path=folder/'tables/fill_counts.csv'
    if path.is_file():
        from manuscript import table
        t=pd.read_csv(path)
        t=t[t.term.eq("interaction")|t.term.str.contains("_unsweet_vs_")]
        table(d,["Layer","Drink","Comparison","Estimable","q < .05"],
              t[["layer","drink","term","estimable","q05"]].itertuples(index=False,name=None))
    t=pd.read_csv(folder/"genetics/target_rg.csv")
    from manuscript import table
    table(d,["Contrast","Genetic correlation or difference","SE","Status"],
          t[["drink","estimate","se","status"]].itertuples(index=False,name=None))

def quick(y,screen,out,sweet=None):
    from manuscript import doc,table
    x=screen.loc[screen.outcome.eq(y)].sort_values(['rg_q','food'],na_position='last')
    if x.empty:raise ValueError('No screened results for '+y)
    name=x.outcome_label.iloc[0];d=doc();d.add_heading('Food liking and '+name,0)
    d.add_paragraph(f'{len(x)} traits were screened. {x.rg.notna().sum()} had a genetic correlation estimate and {x.rg_q.lt(.05).sum()} passed the within-outcome 5% false discovery threshold. Direction follows the original food-liking GWAS.')
    cols=['food','food_label','rg','rg_se','rg_q'];table(d,['ID','Trait','Genetic correlation','SE','q'],x[cols].head(12).itertuples(index=False,name=None))
    if sweet:sweet_summary(d,sweet)
    d.save(out/'Trait_report.docx')
    x.to_excel(out/'Trait_screen.xlsx',index=False)
def run(a):
    from sources import PATTERNS
    from figures import figure_keys,draw
    from phenotype import local_tracks
    from manuscript import build
    from results import prepare,add_brain,panel_status
    source=None
    if a.archive:
        data=archived();origin='Published archive from jielab/analysis, commit 60c5dcda5904068ca0c8e97a9a8c9b23d810cf92.'
        status=pd.read_csv(HERE/'data/archive_smr_status.csv')
    elif a.source_book:
        origin=str(a.source_book.resolve());data=from_workbook(a.source_book,screen_only=a.mode=='each')
        status=pd.read_excel(a.source_book,sheet_name='Follow-up status') if a.mode!='each' else pd.DataFrame()
        if not status.empty:status=status[status.Analysis.str.startswith('pair-smr')]
    else:
        if a.run_dir:source=a.run_dir.resolve()
        else:
            from paper_run import select_run
            source=select_run(a,sys.argv[1:])
            if source is None:return
        if not source or not (source/'complete.json').is_file():raise ValueError('No completed analysis run; supply --source-book or --archive for the published edition.')
        origin=str(source.resolve());data=live(source) if ('nhb' in a.mode and a.paper_Y=='edu') else {1:pd.read_csv(source/'screen/pairs.tsv',sep='\t')}
        records=[]
        for p in sorted(source.glob('followup/*/pair-smr*.json')):
            j=json.loads(p.read_text());records += [(j['outcome'],r.get('food'),r['status']) for r in (j['pairs'] or [{'status':'no_selected_pair'}])]
        status=pd.DataFrame(records,columns=['Outcome','Food','Status'])
    outcomes=list(dict.fromkeys(data[1].outcome)) if not a.gwas_Y else a.gwas_Y.split(',')
    if not set(outcomes)<=set(data[1].outcome):raise ValueError('Selected outcomes absent from the input screen')
    def generate(y,article):
        sweet=None
        if source is not None:
            candidate=source/'sweet'/y
            screened=data[1][data[1].outcome==y]
            required='sweet_planned' in screened and set(screened.food)>={'G738','G855'}
            if required or candidate.exists():
                if not (candidate/'COMPLETE').is_file():raise ValueError("Incomplete sweet analysis at "+str(candidate))
                meta=json.loads((candidate/'provenance.json').read_text())
                if meta['outcome']!=y or meta['run']!=source.name:raise ValueError("Sweet data provenance mismatch")
                sweet=candidate
        if not re.fullmatch(r'[A-Za-z0-9_-]+',y):raise ValueError('Invalid trait ID')
        base=a.output_dir/('nhb' if article else 'each')/y;base.mkdir(parents=True,exist_ok=True)
        stage=Path(tempfile.mkdtemp(prefix='.building-',dir=base))
        try:
            if article and y=='edu':
                t=prepare(data,([sweet] if sweet and not a.sweet_run else [])+a.sweet_run,a.ag2_scores)
                if source is not None:
                    local_tracks(t,source)
                    ledger = panel_status(source / "followup/edu")
                    if not ledger.empty:
                        t["brain_panel_status"] = ledger
                if a.brain_run:
                    add_brain(t,a.brain_run);local_tracks(t,a.brain_run,brain=True)
                keys=figure_keys(t)
                with concurrent.futures.ProcessPoolExecutor(max_workers=min(a.jobs,len(keys))) as pool:
                    jobs=[pool.submit(draw,k,t,stage) for k in keys]
                    for fut in jobs:fut.result()
                build(t,stage,origin,status)
                # Educational-article names also work when exported beside historical FLT drafts.
                import hashlib
                digest={}
                for name in ('Main','Supp'):
                    source_doc=stage/f'flt_{name}.docx'
                    version="v5" if source is not None and "brain_panel_status" in t and t["brain_panel_status"].Tissue.eq("BrainMeta_Cortex").any() else ("v4" if sweet else "v3")
                    article_copy=stage/f'FLT_EDU_NHB_{name}_{version}.docx'
                    shutil.copyfile(source_doc,article_copy)
                    digest[source_doc.name]=digest[article_copy.name]=hashlib.sha256(source_doc.read_bytes()).hexdigest()
                (stage/'document_sha256.json').write_text(json.dumps(digest,indent=2)+'\n')
            elif article:
                from outcome import build as build_outcome
                build_outcome(y,data[1],status,stage,sweet)
            else:quick(y,data[1],stage,sweet)
            (stage/'source.txt').write_text(origin+'\n')
            name=datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S')+'-'+uuid.uuid4().hex[:8]
            target=base/name;stage.rename(target)
            link=base/('.latest-'+name);link.symlink_to(name,target_is_directory=True);os.replace(link,base/'latest')
            print(base/'latest',flush=True)
        finally:
            if stage.exists():shutil.rmtree(stage)
    if 'each' in a.mode:
        with concurrent.futures.ThreadPoolExecutor(max_workers=a.jobs) as pool:list(pool.map(lambda y:generate(y,False),outcomes))
    if 'nhb' in a.mode:generate(a.paper_Y,True)
if __name__=='__main__':
    p=argparse.ArgumentParser(description='Per-outcome reports and a focused article from completed fits')
    p.add_argument('mode',choices=('nhb','each','each,nhb'));p.add_argument('--dir-output',type=Path,default=Path(os.getenv('FLT_PROJECT',str(Path(os.getenv('ANALYSIS_ROOT','.'))/'flt'))));p.add_argument('--panel',default='available')
    src=p.add_mutually_exclusive_group();src.add_argument('--source-book',type=Path);src.add_argument('--archive',action='store_true');src.add_argument('--run-dir',type=Path)
    p.add_argument('--output-dir',type=Path);p.add_argument('--paper-Y',default='edu');p.add_argument('--gwas-Y');p.add_argument('--jobs-N',dest='jobs',type=int,default=3)
    p.add_argument('--sweet-run',type=Path,action='append',default=[]);p.add_argument('--ag2-scores',type=Path);p.add_argument('--brain-run',type=Path);a=p.parse_args()
    if "nhb" in a.mode and not re.fullmatch(r'[A-Za-z0-9_-]+',a.paper_Y):p.error("Invalid paper outcome")
    if a.jobs<1:p.error('Positive --jobs-N required')
    if a.output_dir is None:a.output_dir=a.dir_output/'paper'
    run(a)
