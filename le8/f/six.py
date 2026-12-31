"""Exploratory M4. Estimate one projection per LE8 component in the fit partition."""
from pathlib import Path
import re
import zlib
import numpy as np
import pandas as pd
from cohort import SCORES, read_score
from score_paths import score_file
from sklearn.metrics import roc_curve

LABELS=['Mean','Mean + C','Mean + C + G','Residual mean + C','New + G','New + C + G']
DEFINITION='component_pgs_fit_only_v1'


def inputs(opt, endpoints):
    """Resolve optional scores. A missing or invalid M4 input never changes other cohorts."""
    names = dict(zip(SCORES, SCORES))
    mode = 'trait'
    if opt.component_pgs:
        try:
            m = pd.read_csv(opt.component_pgs, sep='\t', dtype=str, keep_default_na=False)
            if (list(m) not in (['component','trait'], ['component','path'])
                or len(m) != 8 or set(m.component) != set(SCORES)):
                raise ValueError('Expected component and trait (or path), one row for each LE8 component')
            mode = m.columns[1]
            names = m.set_index('component')[mode].to_dict()
        except (OSError, ValueError, EOFError, zlib.error) as e:
            return {k:dict(status='invalid_map', reason=str(e)) for k in SCORES}
    result = {}
    used = set()
    for k in SCORES:
        rec = result[k] = dict(status='ready')
        try:
            if mode == 'path':
                f = opt.component_pgs.parent / Path(names[k]).expanduser()
                match = re.fullmatch(r'([\w.-]+)\.(csx|cojo|top)\.pgs(?:\.gz)?', f.name)
                if not match:
                    raise ValueError('Expected a YGB individual score path ending in .METHOD.pgs[.gz]')
                trait = match.group(1)
            else:
                trait = names[k]
                if not re.fullmatch(r'[\w-][\w.-]*',trait):
                    raise ValueError('Invalid component trait name')
                f = score_file(opt.pgs_dir, trait, opt.pgs_format)
            rec.update(pgs=trait, path=str(f))
            if trait in endpoints or trait in used:
                raise ValueError('An endpoint PGS or repeated component PGS is not permitted')
            used.add(trait)
            st = f.stat()
            if not f.is_file() or not st.st_size:
                raise ValueError('Not a nonempty score file')
            rec['stamp'] = [st.st_size, st.st_mtime_ns]
        except FileNotFoundError:
            rec.update(status='missing_file')
        except (OSError, ValueError) as e:
            rec.update(status='invalid_input', reason=str(e))
    return result


def project(d, fit, out, opt):
    """Center each component PGS at its fit mean. Preserve the points scale before averaging."""
    rows = []
    fit = np.asarray(fit, dtype=bool)
    total = np.zeros(len(d), dtype=float)
    for k in SCORES:
        record = opt.m4_inputs[k].copy()
        stamp = record.pop('stamp', None)
        row = dict(component=k, fit_n=int(fit.sum()), cohort_n=len(d), **record)
        rows.append(row)
        if row['status'] != 'ready':
            continue
        try:
            f = Path(row['path'])
            score, _, row['matched'] = read_score(d, f, row['pgs'])
            st = f.stat()
            if stamp != [st.st_size, st.st_mtime_ns]:
                raise ValueError('Score changed during analysis')
            if row['matched'] != len(d):
                row.update(status='incomplete_IID_coverage')
                continue
            g = score.to_numpy(dtype=float)
            x = d[k+'.pts'].to_numpy(dtype=float)
            mu = g[fit].mean()
            gc = g - mu
            xc = x[fit] - x[fit].mean()
            gg = gc[fit] @ gc[fit]
            if not np.isfinite(gg) or gg <= 0:
                raise ValueError('No fit-set PGS variation')
            beta = (gc[fit] @ xc) / gg
            adjusted = x - beta * gc
            if not np.isfinite(adjusted).all():
                raise ValueError('Non-finite adjusted score')
            total += adjusted
            err = xc - beta * gc[fit]
            den = xc @ xc
            row.update(status='ok', pgs_fit_mean=mu, beta_points=beta,
                       fit_R2=1-err@err/den if den>0 else np.nan,
                       residual_score_moment=gc[fit]@err/fit.sum())
        except (ValueError, OSError, EOFError, zlib.error, OverflowError) as e:
            row.update(status='invalid_score', reason=str(e))
    failed = [r['component']+'='+r['status'] for r in rows if r['status'] != 'ok']
    pd.DataFrame(rows).to_csv(out/'mean_projection.csv',index=False)
    if failed:
        print('M4 unavailable. '+', '.join(failed), flush=True)
        return None
    # Same orientation as M2. No clipping or variance rescaling of the eight components.
    return 1.0 - total / 800.0


def design(main,adj):
    return ['equal','adj_equal','adj_equal_pgs','adj_minus_pgs',main,adj]

def comparisons(keys):
    return [(keys[i-1],keys[j-1]) for i,j in [(2,1),(3,2),(4,2),(4,3),(5,1),(6,1),(6,2),(6,3),(6,4),(6,5)]]

def exports(out,keys,test,scores,pred,continuous,*,include_m4):
    mode='continuous' if continuous else 'risk'
    measure='R2' if continuous else 'AUC'
    t=pd.read_csv(out/(mode+'_test.csv')).set_index('model').reindex(keys).reset_index()
    codes=['M'+str(i+1) for i in range(6)]
    t.insert(0,'id',codes);t.insert(1,'label',LABELS)
    t.insert(2,'measure',measure)
    t['model_status']=['estimated' if k in pred else 'unavailable_component_pgs' for k in keys]
    t['exploratory']=t.id.eq('M4')
    if not include_m4:
        t=t.loc[t.id!='M4']
    t.to_csv(out/'six_models.csv',index=False)
    c=pd.read_csv(out/(mode+'_contrasts.csv'))
    lookup=dict(zip(keys,codes))
    cp=set(comparisons(keys))
    c=c.loc[[(i,j) in cp for i,j in zip(c.model,c.reference)]].copy()
    c['id']=c.model.map(lookup);c['versus']=c.reference.map(lookup)
    c['measure']=measure
    c.to_csv(out/'six_contrasts.csv',index=False)
    if continuous:return
    grid=np.linspace(0,1,201);rows=[]
    for k,code in zip(keys,codes):
        if k not in pred:continue
        a,b,_=roc_curve(test.case,pred[k],sample_weight=test.w)
        # Upper empirical staircase at each fixed FPR, never export individual thresholds.
        ix=np.maximum(np.searchsorted(a,grid,side='right')-1,0)
        rows.append(pd.DataFrame(dict(id=code,model=k,FPR=grid,TPR=b[ix],AUC=scores[k])))
    pd.concat(rows).to_csv(out/'six_ROC.csv',index=False)


def without_old_m4(name, t):
    """Preserve completed primary analyses but never re-label the old disease-PGS projection."""
    if name == 'mean_projection.csv':
        return pd.DataFrame({'component': SCORES, 'status': 'needs_refit'})
    if name == 'status.csv':
        t['M4_status'] = 'needs_refit'
    elif name == 'six_models.csv':
        old = t.id.eq('M4')
        t.loc[old, t.columns.difference(['id','label','measure','model'])] = ''
        t['model_status'] = np.where(old,'needs_refit','estimated')
        t['exploratory'] = old
    else:
        for col in ('model','reference'):
            if col in t:
                t = t.loc[~t[col].isin(['minus_pgs','adj_minus_pgs'])].copy()
    return t
