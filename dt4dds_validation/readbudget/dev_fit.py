"""Development fit (uses only the 13 existing DT4DDS settings, whose outcomes are known).
Gap of each curve at the observed 10% crossing of our decoder: g = curve(c10_obs) - density."""
import os, sys, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from curves import setting_curves, value_at, HERE
S = json.load(open(os.path.join(HERE, 'results', 'summary.json')))
rows = []
for k, v in S.items():
    P = json.load(open(os.path.join(HERE, f'predictions_{k}.json')))
    cv = setting_curves(k); c = v['observed']['ours_c10']; d = v['density']
    ext = (k == 'Asig10')     # crossing extrapolated beyond the tested grid
    rows.append(dict(setting=k, density=d, c10_obs=c, extrapolated=ext, fitted_pd=P['P1_fitted_rates']['pd'], fitted_ps=P['P1_fitted_rates']['ps'],
                     gap_L=value_at(cv['L'], c) - d, gap_D=value_at(cv['D'], c) - d, cv=P['cal_cv'], dropout=P['cal_dropout_fraction']))
for r in rows: print({k: (round(x, 4) if isinstance(x, float) else x) for k, x in r.items()})
json.dump(rows, open(os.path.join(HERE, 'readbudget', 'dev_rows.json'), 'w'), indent=1)
