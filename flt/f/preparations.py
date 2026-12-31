"""Display labels and the four marginal LDSC rows for the paper."""
import re
import numpy as np
import pandas as pd

RATINGS = [('G741', 'Unsweetened coffee'), ('G740', 'Sweetened coffee'),
           ('G858', 'Unsweetened tea'), ('G857', 'Sweetened tea')]
EDUCATION = [('edu', 'EA'), ('Cog', 'Cog EA'), ('NonCog', 'NonCog EA')]

def label(value):
    if not isinstance(value, str):
        return value
    value = value.replace('Sweet coffee drinks', 'Sweet coffee house drinks')
    return re.sub(r'\b(NonCog|Cog)(?:EA\b|\b(?! EA\b))',r'\1 EA',value)

def table_one(marginals, sizes):
    # These are the same pairwise estimates as Fig. 1 and Fig. 3a.
    # Within-person, joint and summed scores are reported separately.
    m = marginals.set_index(['trait1', 'trait2'])
    n = sizes.set_index('id')
    rows = []
    for item, title in RATINGS:
        sample = n.loc[item]
        counts = [int(sample.N_min), int(sample.N_max)]
        row = {'Rating':title, 'GWAS n':'–'.join(f'{i:,}' for i in dict.fromkeys(counts))}
        for key, text in EDUCATION:
            v = m.loc[(item,key)]
            if not np.isfinite(v.rg) or not np.isfinite(v.rg_se) or v.rg_se<=0:
                raise ValueError(f'Invalid marginal genetic correlation for {item} and {key}')
            margin = 1.959964 * v.rg_se
            row[text+' (95% CI)'] = f'{v.rg:.3f} ({v.rg-margin:.3f}, {v.rg+margin:.3f})'.replace('-', '−')
        rows.append(row)
    return pd.DataFrame(rows)
