"""Score the frozen read-budget predictions against the held-out test pools (run only after decoding finishes)."""
import os, sys, json, numpy as np
from scipy.optimize import minimize
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

def fit_c10(c, y):
    x = np.log(c)
    def nll(b):
        z = np.clip(b[0] + b[1] * x, -30, 30); p = 1 / (1 + np.exp(-z)); p = np.clip(p, 1e-9, 1 - 1e-9)
        return -np.sum(y * np.log(p) + (1 - y) * np.log(1 - p))
    b = minimize(nll, [10.0, -10.0], method='Nelder-Mead', options=dict(maxiter=4000, xatol=1e-6, fatol=1e-9)).x
    if b[1] >= 0: return None
    return float(np.exp((np.log(0.1 / 0.9) - b[0]) / b[1]))

def score(name):
    P = json.load(open(os.path.join(HERE, 'readbudget', f'pred_{name}.json')))
    import glob
    T = []
    for fn in sorted(glob.glob(os.path.join(HERE, 'results', f'rb_trials_{name}_test*.jsonl'))):
        pool = fn.rsplit('_test', 1)[1].split('.')[0]
        for l in open(fn):
            t = json.loads(l)
            if t['method'] == 'turbo': t['file'] = f"{pool}:{t['codeword']}"; T.append(t)
    files = sorted({t['file'] for t in T}); covs = sorted({t['cov'] for t in T})
    fail = {(t['file'], t['cov']): 0 if t['ok'] else 1 for t in T}
    c = np.array([cv for f in files for cv in covs if (f, cv) in fail]); y = np.array([fail[(f, cv)] for f in files for cv in covs if (f, cv) in fail])
    c10 = fit_c10(c, y)
    rng = np.random.default_rng(1); boots = []
    for _ in range(1000):
        fs = rng.choice(files, len(files))
        cc = np.array([cv for f in fs for cv in covs if (f, cv) in fail]); yy = np.array([fail[(f, cv)] for f in fs for cv in covs if (f, cv) in fail])
        v = fit_c10(cc, yy)
        if v: boots.append(v)
    fer = {cv: float(np.mean([fail[(f, cv)] for f in files if (f, cv) in fail])) for cv in covs}
    resolved = bool(c10 and covs[0] <= c10 <= covs[-1] and any(fer[cv] > 0.1 for cv in covs if cv < c10) and any(fer[cv] <= 0.1 for cv in covs if cv > c10))
    out = dict(setting=name, in_domain=P['in_domain'], n_files=len(files), grid=covs, fer=fer, c10=c10,
               c10_CI95=[float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))] if boots else None, resolved=resolved)
    for k in ('M1', 'B1', 'B2', 'B2c'):
        if P[k] is not None and c10: out[k] = dict(pred=P[k], signed=P[k] - c10, abs=abs(P[k] - c10), rel=abs(P[k] - c10) / c10)
    lo, hi = P['M1_PI90']; out['M1_PI90'] = [lo, hi]; out['M1_PI_covers'] = bool(c10 and lo is not None and hi is not None and lo <= c10 <= hi)
    out['M1_PI_width'] = (hi - lo) if lo is not None and hi is not None else None
    out['below_floor_any_success'] = any(not fail[(f, cv)] for (f, cv) in fail if P['floor'] and cv < P['floor'])
    out['floor'] = P['floor']
    return out

if __name__ == '__main__':
    R = [score(n) for n in sys.argv[1:]]
    json.dump(R, open(os.path.join(HERE, 'readbudget', 'heldout_results.json'), 'w'), indent=1)
    for r in R: print(json.dumps({k: v for k, v in r.items() if k not in ('fer',)}))
