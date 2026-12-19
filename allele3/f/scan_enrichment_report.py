"""Render completed scan-enrichment tables without re-reading variant scans."""
import copy
import csv
import gzip
import json
import shutil
from pathlib import Path
from types import SimpleNamespace


def rows(path):
    opener=gzip.open if path.suffix=='.gz' else open
    with opener(path,'rt') as stream:
        result=[]
        for row in csv.DictReader(stream,delimiter='\t'):
            for key,value in row.items():
                if value in ('True','False'): row[key]=(value=='True');continue
                if value in ('','NA','None','nan'): row[key]=None;continue
                try: row[key]=int(value)
                except ValueError:
                    try: row[key]=float(value)
                    except ValueError: pass
            result.append(row)
        return result


def render(source,out,targets=('gnomad','allofus')):
    source,out=Path(source),Path(out)
    receipt=source/'qc/enrichment_status.json'
    if not receipt.is_file(): return None
    status=json.loads(receipt.read_text())
    if status.get('status')!='complete': return None
    from enrichment_regions import RegionHighlighter
    from research_tests import render_enrichment_report
    from herv_cohort import update_highlight_reports
    selected=[r for r in status['targets'] if r['target'] in targets and r['status']=='complete']
    if not selected: return None
    status=copy.deepcopy(status)
    status['targets']=[]
    for item in selected:
        target=item['target']
        src=source/'enrichment'/target
        dest=out/'enrichment'/target
        dest.mkdir(parents=True)
        for path in src.iterdir():
            if path.is_file():
                shutil.copy2(path, dest/path.name)
        shutil.copytree(src/'qc', dest/'qc')
        meta=json.loads((dest/'qc/region_highlights.json').read_text())
        regions=rows(dest/'regions.tsv.gz')
        highlights=rows(dest/'highlights.tsv.gz')
        painter=RegionHighlighter.__new__(RegionHighlighter)
        painter.out=dest
        painter.a=SimpleNamespace(target=target,ref=meta['ref'])
        painter.fold=meta['threshold']
        painter.sizes=sorted({r['window_bp'] for r in regions if r['window_bp']}) or [100000]
        painter.plot(regions,highlights)
        painter.report(highlights,meta)
        estimates=rows(dest/'enrichment.tsv')
        args=SimpleNamespace(target=target,ref=meta['ref'],highlight_fold=meta['threshold'])
        render_enrichment_report(dest,args,estimates,list(estimates[0]) if estimates else [],meta)
        row=copy.deepcopy(item)
        row.update(out=str(dest),report=str(dest/'highlights.html'),
                   enrichment_manifest=str(dest/'qc/manifest.json'))
        status['targets'].append(row)
    if {r['target'] for r in selected}=={'gnomad','allofus'}:
        from highlight_compare import compare_regions
        status['comparison']=compare_regions(out/'enrichment/gnomad',out/'enrichment/allofus',out/'enrichment/comparison')
    else: status['comparison']=dict(status='not_requested')
    status['completed_targets']=len(selected)
    status['report']=str(out/'herv_highlights.html')
    status['source_receipt']=str(receipt)
    (out).mkdir(parents=True,exist_ok=True)
    (out/'qc').mkdir(parents=True,exist_ok=True)
    update_highlight_reports(SimpleNamespace(out=out,enrichment_fold=status["fold_cutoff"]),status)
    (out/'qc/enrichment_status.json').write_text(json.dumps(status,indent=2))
    return status
