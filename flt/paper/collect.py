"""Read only the screen and beverage files needed for this paper, never old paper outputs."""
from concurrent.futures import ThreadPoolExecutor
import pandas as pd
import numpy as np
from item_contrasts import screen_bounds

DRINKS = {'coffee': ['G741','G740','G738','G739'], 'tea': ['G858','G857','G855','G856']}
FOCAL = ['G738','G855']
ITEMS = sum(DRINKS.values(), [])
MEASURES = ['Without','With','Difference','Maximum']

def read(p):
    d = pd.read_csv(p, sep=',' if p.suffix=='.csv' else '\t', low_memory=False, float_precision='round_trip')
    if 'eid' in d.columns:
        raise ValueError('Participant table cannot enter aggregate archive')
    return d

def oriented(frame, key, cols):
    d = frame.copy()
    mask = d[key].isin(FOCAL)
    for col in cols:
        d.loc[mask,col] *= -1
    if 'lower' in d and 'upper' in d:
        d.loc[mask,['lower','upper']] = -d.loc[mask,['upper','lower']].values
    return d

def ingest(root, panel, workers, manifest):
    paths = {
        'screen': root/'screen/pairs.tsv',
        'rg_methods': root/f'02ldsc/{panel}/ldsc_hdl_results.csv',
        'ratings': root/'cohort-associations/cross-sectional.csv',
        'mr': root/f'02uvmr/{panel}/uvmr_sensitivity_table.csv',
        **{k:root/f'followup/edu/{k}/overlap/overlap-mrlap.csv' for k in FOCAL}
    }
    for file in sorted((root/f'02ldsc/{panel}/inputs').glob('inputs-*.csv')):
        paths['N_'+file.name] = file
    for file in sorted((root/'sweet/edu/genetics/components/inputs').glob('inputs-*.csv')):
        paths['N_component_'+file.name]=file
    for p in paths.values():
        if not p.resolve().is_relative_to(root.resolve()):
            raise ValueError('Path outside current analysis: '+str(p))
    with ThreadPoolExecutor(max_workers=min(workers,8)) as pool:
        t = dict(zip(paths,pool.map(read,paths.values())))
    screen = t['screen']
    if screen.duplicated(['outcome','food']).any() or set(screen.outcome)!=set(manifest['outcomes']):
        raise ValueError('Screen and completion receipt disagree')
    if set(screen.groupby('outcome').size())!={screen.food.nunique()}:
        raise ValueError('Incomplete food by outcome grid')
    if not set(ITEMS)<=set(screen.loc[screen.outcome=='edu','food']):
        raise ValueError('Eight paired beverage traits are required')
    return t

def derive(t, sw, target):
    def write(name,d):
        if d.empty or 'eid' in d:
            raise ValueError('Missing or unsafe publication table '+name)
        d.to_csv(target/(name+'.csv'),index=False)
    sc = t['screen']
    keep = 'food food_label outcome rg rg_se rg_p rg_q h2_z_flt h2_z_outcome reverse_b reverse_se reverse_p reverse_nsnp reverse_q ea2_b ea2_se ea2_p ea2_q ea2_n_iv'.split()
    s = oriented(sc[keep], 'food', ['rg','reverse_b','ea2_b'])
    mask = s.food.isin(FOCAL)
    s.loc[mask,'food_label'] += ' (without minus with sugar)'
    write('D01_screen',s)
    methods = t['rg_methods']
    d = methods[methods.trait2.eq('edu') & methods.trait1.isin(ITEMS)].copy()
    cols = 'trait1 trait2 method status rg rg_se rg_p FDR'.split()
    d = oriented(d[cols], 'trait1', ['rg'])
    if d.duplicated(['trait1','method']).any():
        raise ValueError('Duplicate genetic correlations')
    d['lower'] = d.rg - 1.96*d.rg_se
    d['upper'] = d.rg + 1.96*d.rg_se
    current = d[d.method.eq('ldsc')].set_index('trait1').loc[ITEMS]
    prior = s[s.outcome.eq('edu')].set_index('food').loc[ITEMS]
    if not np.allclose(current.rg,prior.rg,atol=1e-8,equal_nan=True):
        raise ValueError('Genetic correlation estimates disagree with screen')
    write('D16_method_comparison',d)
    write('D17_component_bounds',read(sw/'tables/component_bounds.csv'))
    ratings = t['ratings']
    r = ratings[ratings.food.isin(ITEMS)&ratings.outcome.eq('edu')&ratings.direction.eq('measure_to_liking')&ratings.model.eq('demographic')]
    r = oriented(r,'food',['beta'])
    r['drink'] = r.food.map({k:d for d,ids in DRINKS.items() for k in ids})
    r['measure'] = r.food.map(dict(zip(ITEMS, MEASURES*2)))
    n = pd.concat([v for k,v in t.items() if k.startswith('N_')])
    n = n[n.id.isin(ITEMS+['edu','Cog','NonCog'])][['id','N_min','N_max']].drop_duplicates()
    if not set(ITEMS+['edu'])<=set(n.id) or n.id.duplicated().any() or n.N_min.isna().any():
        raise ValueError('Missing or ambiguous GWAS sample sizes')
    write('D12_sample_sizes',n.sort_values('id'))
    r = r.merge(n,left_on='food',right_on='id',validate='many_to_one')
    if len(r)!=8 or r.duplicated(['food','model']).any() or r.beta.isna().any():
        raise ValueError('Expected a demographic model for each of the eight beverage traits')
    write('D02_ratings',r['drink measure food model n beta se lower upper p q N_min N_max'.split()])
    tab = {3:'groups',4:'between_drinks',5:'liking_choice_coverage',6:'liking_choice_groups',
           9:'reform',10:'item_joint_contrasts'}
    for i,key in tab.items():
        write(f'D{i:02d}_'+key,read(sw/'tables'/(key+'.csv')))
    for i,key in [(13,'joint_rg'),(14,'target_rg')]:
        write(f'D{i:02d}_'+key,read(sw/'genetics'/(key+'.csv')))
    # Conservative family over the original search, while reporting only the two focal gaps.
    bounds = screen_bounds(sc).query("outcome == 'edu'")
    if len(bounds)!=2 or not bounds.status.eq('ok').all():
        raise ValueError('Focal item labels, estimates or heritability precision failed verification')
    write('D15_uniform_bounds',bounds)
    d = t['mr']
    d = d[(d.exposure.eq('edu')&d.outcome.isin(FOCAL))|(d.outcome.eq('edu')&d.exposure.isin(FOCAL))]
    write('D19_diagnostics',d['exposure outcome n_mr ivw_Q ivw_Q_df ivw_Q_pval egger_pval analysis_status'.split()])
    lap = pd.concat([t[k].assign(pair_food=k) for k in FOCAL],ignore_index=True)
    if len(lap)!=4 or set(zip(lap.pair_food,lap.direction))!={(k,di) for k in FOCAL for di in ('forward','reverse')}:
        raise ValueError('Incomplete MRlap results')
    lap['analysis'] = lap.direction.map({'reverse':'Education to liking','forward':'Liking to education'})
    cols = 'pair_food analysis status version observed_effect observed_effect_se observed_effect_p corrected_effect corrected_effect_se corrected_effect_p p_difference m_IVs'.split()
    write('D20_MRlap',oriented(lap[cols],'pair_food',['observed_effect','corrected_effect']))
