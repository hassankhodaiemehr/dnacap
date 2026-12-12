"""Pre-registered predictions from the calibration pool only (PROTOCOL.md, P1-P5).
usage: python predict.py SCENARIO [CALTAG]  -> predictions_<SCENARIO>.json (with SHA-256 and UTC time)"""
import sys, os, json, gzip, hashlib, datetime, re, collections, numpy as np, edlib
from scipy.stats import binom, norm
HERE = os.path.dirname(os.path.abspath(__file__))

def coverage_counts(tag, full_only):
    d = os.path.join(HERE, 'runs', tag); m = json.load(open(os.path.join(d, 'meta.json')))
    S = m['F'] * m['S']; n = np.zeros(S, int)
    if full_only:
        for l in open(os.path.join(d, 'cal.pairs')):
            if l.startswith('#'): continue
            k, _, f = l.rstrip('\n').split('\t')
            if f == '1': n[int(k)] += 1
    else:
        cl = json.load(gzip.open(os.path.join(d, 'clusters.json.gz'), 'rt'))
        for k, v in cl.items(): n[int(k)] = len(v)
    return n

def law(counts, p, kmax=60):
    k = np.arange(kmax + 1); u, mlt = np.unique(counts, return_counts=True)
    pi = sum(mm * binom.pmf(k, uu, min(1.0, p)) for uu, mm in zip(u, mlt)) / len(counts)
    pi = np.asarray(pi, float); pi[-1] += max(0.0, 1 - pi.sum()); return pi

def envelope(vals, kmax=60):
    out = np.zeros(kmax + 1); best = 0.0
    for k in range(1, kmax + 1):
        if k in vals: best = max(best, vals[k])
        out[k] = best
    return out

def curves(air):
    rows = air['models']['geom_pos_full']['sandwich']
    ub = {r['k']: r['ub'] for r in rows}; lbm = {r['k']: r['lb'] for r in rows}
    up = np.full(61, 2.0); up[0] = 0
    for k in range(1, 61):
        kk = min([x for x in ub if x >= k], default=None); up[k] = ub[kk] if kk is not None else 2.0
    est = {r['k']: (r['air'], r['air_se']) for r in air['air_k']}
    for k, v in air.get('air_soft', {}).items():
        k = int(k)
        if k not in est or v['air'] > est[k][0]: est[k] = (v['air'], v['se'])
    J = len(est); z = norm.ppf(1 - 0.05 / (2 * J))
    lo = envelope({k: a - z * s for k, (a, s) in est.items()}); mlo = envelope(lbm)
    return up, lo, mlo, est, z

def crossing(counts, curve, dens, cbar, grid):
    for c in grid:
        if law(counts, c / cbar) @ curve >= dens: return float(c)
    return None

if __name__ == '__main__':
    args = [x for x in sys.argv[1:] if not x.startswith('--')]; cls = [x[8:] for x in sys.argv[1:] if x.startswith('--class=')]
    scen = args[0]; tag = args[1] if len(args) > 1 else f'{scen}_cal'
    m = json.load(open(os.path.join(HERE, 'runs', tag, 'meta.json')))
    air = json.load(open(os.path.join(HERE, 'calib', f'air_{scen}.json')))
    dens = m['density']; up, lo, mlo, est, z = curves(air)
    n_all = coverage_counts(tag, False); n_full = coverage_counts(tag, True)
    cbar = n_all.mean(); f = n_full.sum() / n_all.sum()
    grid = np.round(np.arange(0.5, cbar, 0.05), 2)
    # coverage c = mean assigned (length-accepted, index-assigned) reads per strand; UB: every assigned read;
    # LB: full-payload reads only (the measured rates are measured on them)
    c_ub = crossing(n_all, up, dens, cbar, grid)
    c_lb = None
    for c in grid:
        if law(n_full, c / cbar) @ lo >= dens: c_lb = float(c); break
    c_mlb = None
    for c in grid:
        if law(n_full, c / cbar) @ mlo >= dens: c_mlb = float(c); break
    # P3 rule calibrated on the seven public datasets with uniform-like designs (Table 3, v13)
    lowerr = (cls[0] == 'low') if cls else scen in ('A', 'D')
    if c_lb is None: p3 = None
    elif lowerr: p3 = [round(c_lb - 0.05, 2), round(c_lb + 0.20, 2)]
    else: p3 = [round(1.34 * c_lb, 2), round(2.10 * c_lb, 2)]
    fitted = {k: air['models']['geom_pos_full'][k] for k in ('pi', 'pd', 'ps')}
    pool_curve = {str(c): dict(upper=float(law(n_all, c / cbar) @ up), lower=float(law(n_full, c / cbar) @ lo),
                              p0=float(law(n_all, c / cbar)[0])) for c in (1, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10)}
    out = dict(error_class='low' if lowerr else 'error-prone', scenario=scen, calibration_tag=tag, density=dens, coverage_unit='assigned reads per strand',
               P1_fitted_rates=fitted, cal_mean_coverage=float(cbar), cal_full_fraction=float(f),
               cal_dropout_fraction=float((n_all == 0).mean()), cal_cv=float(n_all.std() / n_all.mean()),
               P2_c_UB=c_ub, P2_c_LB=c_lb, model_LB_coverage=c_mlb, P3_c10_interval=p3,
               P3_rule='low-error: [c_LB-0.05, c_LB+0.20]; error-prone: [1.34 c_LB, 2.10 c_LB] (public-data calibration)',
               P4='no receiver 10%-crossing below P2_c_UB', P5='our receiver crosses below Trellis BMA',
               measured_rates={str(k): [a, s] for k, (a, s) in sorted(est.items())}, z_simultaneous=float(z),
               ub_k={str(k): float(up[k]) for k in (1, 2, 3, 5, 10)}, pool_curve=pool_curve)
    blob = json.dumps(out, sort_keys=True).encode()
    out['sha256'] = hashlib.sha256(blob).hexdigest(); out['frozen_utc'] = datetime.datetime.utcnow().isoformat() + 'Z'
    json.dump(out, open(os.path.join(HERE, f'predictions_{scen}.json'), 'w'), indent=1)
    print(scen, 'density', round(dens, 3), 'cbar', round(cbar, 2), 'f', round(f, 3), 'c_UB', c_ub, 'c_LB', c_lb, 'P3', p3)
