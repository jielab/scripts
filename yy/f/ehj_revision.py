"""Render the revised CAD submission from the study outputs or an aggregate source workbook."""
import argparse
import json
import os
from pathlib import Path
from shutil import copy2
from tempfile import TemporaryDirectory

from file_lock import file_lock
from ehj_revision_figures import render as figures
from ehj_revision_graphic import render as graphic

def main():
    root = Path(__file__).resolve().parents[3]
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--analysis-root', type=Path, default=Path(os.environ.get('DIR_WORK',root))/'analysis/yy')
    p.add_argument('--source-book', type=Path, help='Use CAD_figure_data.xlsx to redraw without participant-level files')
    p.add_argument('--output-dir', type=Path, help='Output folder under ANALYSIS_ROOT/paper/ehj (cad_final or cad_submission)')
    p.add_argument('--final', action='store_true', help='Build the five-figure final CAD submission')
    p.add_argument('--cad-bwas-book', type=Path, help='Run-specific CAD BWAS workbook')
    p.add_argument('--expected-bwas-runs',type=json.loads,help=argparse.SUPPRESS)
    args = p.parse_args()
    edition = 'cad_final' if args.final else 'cad_submission'
    out = (args.output_dir or args.analysis_root/'paper/ehj'/edition).resolve()
    out.mkdir(parents=True,exist_ok=True)
    with file_lock(out.parent/(out.name+'.lock')), TemporaryDirectory(dir=out.parent) as tmp:
        stage = Path(tmp)
        book = stage/'CAD_figure_data.xlsx'
        if args.source_book:
            copy2(args.source_book,book)
        else:
            from ehj_revision_data import build
            build(args.analysis_root,book,final=args.final,cad_bwas_book=args.cad_bwas_book,expected_runs=args.expected_bwas_runs)
        if args.final:
            import pandas as pd
            from ehj_figure5 import render as figure5
            from ehj_final_graphic import render as final_graphic
            with pd.ExcelFile(book) as src:
                required = {'bwas_priority','bwas_sensitivity','bwas_LDL_estimates','baseline_characteristics','bbc_policy_value','manuscript_index'}
                missing = required.difference(src.sheet_names)
                if missing:
                    raise ValueError('This workbook predates the final BWAS submission. Use the final CAD_figure_data.xlsx or run yy.paper.sh final on the full analysis. Missing sheets: '+', '.join(sorted(missing)))
            figure5(book,stage)
            final_graphic(book,stage/'graphic_abstract.pptx')
        else:
            graphic(book,stage/'graphic_abstract.pptx')
        figures(book,stage)
        backup = stage/'previous'
        backup.mkdir()
        installed = []
        try:
            for item in sorted(stage.glob('*.*')):
                target = out/item.name
                old = backup/item.name
                if target.exists():
                    os.replace(target,old)
                installed.append((target,old))
                os.replace(item,target)
        except BaseException:
            for target,old in reversed(installed):
                target.unlink(missing_ok=True)
                if old.exists():
                    os.replace(old,target)
            raise
    print(f'CAD figures, graphical abstract and source workbook written to {out}',flush=True)

if __name__=='__main__':
    main()
