"""FLT anatomical MRI plots adapted from dose/scripts/s4_4_mri.plot.py.
Uses existing regression CSV; never refits models or changes FDR.
Atlas/package assets are shared read-only from the reference project.
Run directly with a Python environment containing the MRI plotting dependencies:
    ./flt.paper.sh run fig4
All cortical and tract panels use matched named regions in the reference atlases.
"""
import argparse
import os
import sys
from pathlib import Path

ROOT = Path(os.environ["FLT_OUT"])

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--tools-dir', type=Path, default=Path(os.environ['FLT_MRI_TOOLS']))
    p.add_argument('--results', type=Path, default=ROOT/'01lm/mri/mri_lm_results.csv')
    p.add_argument('--out', type=Path, default=Path(os.environ['FLT_PAPER'])/'mri/anatomy')
    p.add_argument('--exposure', type=str)
    args = p.parse_args()
    sys.path[:0] = [str(args.tools_dir/x) for x in
                   ['enigma_packages','ENIGMA','mri_plot_packages']]
    import pandas as pd
    from mri_plot_utils import reference_plots as plots
    r = pd.read_csv(args.results, dtype={'field_id':str})
    required = {'exposure','family','field_id','beta','LCI','HCI','FDR_family','status','model'}
    if not required.issubset(r):
        raise ValueError(f'Missing columns: {required-set(r)}')
    if r.duplicated(['exposure','field_id']).any():
        raise ValueError('Duplicate exposure/field pairs')
    foods = {key:key for key in r.exposure.unique()}
    from tract_atlas import locate, verified
    from mri_plot_utils import tracts_3d
    atlas = locate()
    if not verified(atlas):
        raise FileNotFoundError("Missing verified tract atlas. Check FLT_MRI_ATLAS/ygb_tracts27 or FLT_RESOURCE_DIR/ygb_tracts27.")
    for exposure, food in foods.items():
        if args.exposure and exposure != args.exposure:
            continue
        d = r[r.exposure.eq(exposure)].copy()
        if len(d) != 260:
            raise ValueError(f"{exposure}: expected 260 planned MRI results")
        for column in ("beta","SE","LCI","HCI"):
            d[column] = d[column + "_standardized"]
        out = args.out / exposure
        out.mkdir(parents=True, exist_ok=True)
        plots.EXPOSURE = tracts_3d.EXPOSURE = exposure
        plots.panel_a(d, out)
        tracts_3d.generate(d, out, atlas, render_only=True)

if __name__ == "__main__":
    main()
