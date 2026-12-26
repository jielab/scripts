"""Optional reproduction of outcome-free historical diagnostics. Integrated runs call audit_maps instead."""
import sys,argparse
from pathlib import Path
import numpy as np
import pandas as pd
from graphic import TRAITS,report
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'controls'))
from stability import stability,ensemble_bounds
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--root',type=Path,required=True)
    args=ap.parse_args();root=args.root
    dest=root/'observed';dest.mkdir(exist_ok=True)
    frames=[[],[],[]];bounds=[];ids=None
    for t in TRAITS:
        pp=[]
        m=pd.read_csv(report(root,t,'map.paired.tsv'),sep='\t')
        seeds=sorted(m.loc[~m.seed.str.startswith('mean'),'seed'].unique())
        if len(seeds)!=3:raise ValueError('Historical roster requires exactly three maps')
        for seed in seeds:
            paths=list((root/'controls'/t).glob(f'maps/*/seed-{seed}/predictions.tsv.gz'))
            if len(paths)!=1:raise ValueError('Use a clean copy of the historical maps for '+t)
            data=pd.read_csv(paths[0],sep='\t',dtype={'id':str},keep_default_na=False,float_precision='round_trip')
            if data.columns.tolist()!=['id','control.regional'] or data.id.duplicated().any() or data.id.str.len().min()<1:
                raise ValueError('Invalid map schema or identifiers')
            if ids is None:ids=pd.Index(data.id)
            if not (len(ids)==len(data) and data.id.isin(ids).all()):raise ValueError('Unpaired roster')
            pp.append(data.set_index('id').reindex(ids)['control.regional'].to_numpy(float))
        p=np.column_stack(pp)
        for sub,f in zip(frames,stability(t,p,seeds)):sub.append(f)
        a=pd.read_csv(root/'paper'/t/'locus_ablation/train_ranked/performance.tsv',sep='\t')
        v=m.query('stratum=="ALL" and seed=="mean_of_map_losses" and metric in ("MSE","Brier")').iloc[0]
        base=a.query("ancestry=='ALL' and model=='intact.regional'").iloc[0]
        if abs(base.primary_loss-v.native)>1e-10 or v.n!=base.n_evaluable:raise ValueError('Mismatch in TEST source')
        bounds.append(ensemble_bounds(t,p,int(v.n),v.control,v.native,base.outcome_variance if t!='t2dm' else None))
    for frame,key in zip(frames,['stability','pairs','thresholds']):
        pd.concat(frame).to_csv(dest/(key+'.csv'),index=False)
    pd.DataFrame(bounds).to_csv(dest/'bounds.csv',index=False)
if __name__=='__main__':main()
