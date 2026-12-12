"""Estimated 10% crossings and their uncertainty (reassessment R12), from the exploratory v13/v13b curves.
For each dataset and receiver (ours; best published at its better collapse setting), fit
    failure ~ Binomial(n, logistic(a + b log c))
to the per-coverage counts and solve for c10 (FER = 10%). Uncertainty: cluster bootstrap over the five strand sets
(sets resampled with replacement, the same draw for both receivers, so the ratio is paired), 2,000 replicates, 95%
percentile intervals. Descriptive: the crossing depends on the logistic form; it is reported next to the first
certified passing grid point, not instead of it."""
import json, numpy as np, sys
from scipy.optimize import minimize
R = sys.argv[1]
S = {'v13': json.load(open(f'{R}/v13/summary.json')), 'v13b': json.load(open(f'{R}/v13b/summary.json'))}
M = json.load(open(f'{R}/decoder_merged.json'))
L10 = np.log(0.1 / 0.9)
def fit(cov, n, k):
    x = np.log(cov)
    def nll(t):
        z = t[0] + t[1] * x; p = 1 / (1 + np.exp(-z)); p = np.clip(p, 1e-9, 1 - 1e-9)
        return -(k * np.log(p) + (n - k) * np.log(1 - p)).sum()
    r = minimize(nll, [10.0, -8.0], method='Nelder-Mead', options=dict(maxiter=4000, xatol=1e-6, fatol=1e-9))
    a, b = r.x
    return float(np.exp((L10 - a) / b)) if b < 0 else np.nan
def curve(b, n):
    P = S[b['run']][f"{n}|{b['method']}"]['points']
    cov = np.array([p['cov'] for p in P]); per = np.array([[p['per_set'][str(s)] for s in range(5)] for p in P])  # (pts, set, [n,k])
    return cov, per
rng = np.random.default_rng(1); out = {}
for n, d in M.items():
    o = d['turbo']['best']
    others = [v['best'] for k, v in d.items() if k not in ('turbo', '_summary') and v.get('best', {}).get('reached') and v['best']['run'] != 'v12']
    if not others: continue
    bo = min(others, key=lambda b: b['thr'])
    co, po = curve(o, n); cb, pb = curve(bo, n)
    def est(sets):
        a = fit(co, po[:, sets, 0].sum(1), po[:, sets, 1].sum(1)); b = fit(cb, pb[:, sets, 0].sum(1), pb[:, sets, 1].sum(1))
        return a, b
    a0, b0 = est(np.arange(5))
    bs = np.array([est(rng.integers(0, 5, 5)) for _ in range(2000)])
    ok = np.all(np.isfinite(bs), 1); bs = bs[ok]
    sv = 1 - bs[:, 0] / bs[:, 1]
    out[n] = dict(ours=a0, other=b0, other_method=bo['method'], other_setting=bo['setting'],
                  ours_ci=np.percentile(bs[:, 0], [2.5, 97.5]).tolist(), other_ci=np.percentile(bs[:, 1], [2.5, 97.5]).tolist(),
                  saving=1 - a0 / b0, saving_ci=np.percentile(sv, [2.5, 97.5]).tolist(), nboot=int(ok.sum()),
                  first_cert_ours=o['thr'], first_cert_other=bo['thr'])
    print(f"{n:15s} ours {a0:.2f} [{out[n]['ours_ci'][0]:.2f},{out[n]['ours_ci'][1]:.2f}]  other {b0:.2f} [{out[n]['other_ci'][0]:.2f},{out[n]['other_ci'][1]:.2f}]  saving {100*(1-a0/b0):.0f}% [{100*out[n]['saving_ci'][0]:.0f},{100*out[n]['saving_ci'][1]:.0f}]  cert {o['thr']} vs {bo['thr']}")
json.dump(out, open(f'{R}/crossing.json', 'w'), indent=1)
