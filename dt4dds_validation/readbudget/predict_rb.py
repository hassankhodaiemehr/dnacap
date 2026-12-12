"""Frozen read-budget predictions for one held-out setting, from its calibration pool only.
usage: python predict_rb.py NAME  -> pred_NAME.json (SHA-256 + UTC); also writes ../predictions_NAME.json (decode.py guard)."""
import os, sys, json, hashlib, datetime, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from curves import setting_curves, first_cross, HERE
F = json.load(open(os.path.join(HERE, 'readbudget', 'frozen_predictors.json')))
name = sys.argv[1]; tag = f'{name}_cal'
m = json.load(open(os.path.join(HERE, 'runs', tag, 'meta.json'))); dens = m['density']
air = json.load(open(os.path.join(HERE, 'calib', f'air_{name}.json'))); fit = air['models']['geom_pos_full']
cv = setting_curves(name)
from predict import coverage_counts
n_all = coverage_counts(tag, False); cvar = float(n_all.std() / n_all.mean())
in_domain = (fit['pd'] + fit['ps'] <= F['domain']['max_fitted_del_plus_sub']) and cvar <= F['domain']['max_cv']
out = dict(setting=name, density=dens, fitted_pd=fit['pd'], fitted_ps=fit['ps'], cal_cv=cvar, in_domain=bool(in_domain),
           M1=first_cross(cv['L'], dens + F['g_L']),
           M1_PI90=[first_cross(cv['L'], dens + F['g_L_PI90'][0]), first_cross(cv['L'], dens + F['g_L_PI90'][1])],
           B1=first_cross(cv['L'], dens), B2=first_cross(cv['D'], dens), B2c=first_cross(cv['D'], dens + F['g_D']),
           floor=first_cross(cv['U'], dens))
blob = json.dumps(out, sort_keys=True).encode()
out['sha256'] = hashlib.sha256(blob).hexdigest(); out['frozen_utc'] = datetime.datetime.now(datetime.timezone.utc).isoformat()
json.dump(out, open(os.path.join(HERE, 'readbudget', f'pred_{name}.json'), 'w'), indent=1)
json.dump(dict(P2_c_UB=out['floor'], P3_c10_interval=out['M1_PI90'], readbudget=out), open(os.path.join(HERE, f'predictions_{name}.json'), 'w'), indent=1)
print(json.dumps(out))
