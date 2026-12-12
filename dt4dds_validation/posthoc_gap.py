"""Post hoc (not pre-registered): pool-level measured lower-limit rate at the observed 10% crossing, i.e. the gap in
bits per nucleotide between what the reads carry and the code density at the coverage the receiver needs."""
import sys, json, numpy as np
from predict import coverage_counts, law, curves
for scen in sys.argv[1:]:
    P = json.load(open(f'predictions_{scen}.json')); S = json.load(open('results/summary.json')).get(scen)
    if not S or not S['observed']['ours_c10']: continue
    air = json.load(open(f'calib/air_{scen}.json')); up, lo, mlo, est, z = curves(air)
    tag = P['calibration_tag']; n_all = coverage_counts(tag, False); n_full = coverage_counts(tag, True); cbar = n_all.mean()
    out = {}
    for name in ('ours_c10', 'tbma_c10'):
        c = S['observed'][name]
        if c: out[name] = dict(cov=c, lower=float(law(n_full, c / cbar) @ lo), upper=float(law(n_all, c / cbar) @ up), p0=float(law(n_all, c / cbar)[0]))
    print(scen, 'density', round(P['density'], 3), {k: {kk: round(vv, 4) for kk, vv in v.items()} for k, v in out.items()})
