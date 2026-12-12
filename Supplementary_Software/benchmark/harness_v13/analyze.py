"""File error rate (FER) versus coverage with exact 99% Clopper-Pearson intervals, and the coverage needed for
FER <= 10%: the smallest grid coverage whose upper confidence bound is below 10% and at which every higher grid
coverage also has an estimated FER below 10%. Also the coverage at FER = 50% from a logistic fit (bootstrap CI).
Writes results/summary.json and results/summary.txt."""
import os, json, collections
import numpy as np
from scipy.stats import beta as Beta
from scipy.optimize import minimize
HERE = os.path.dirname(os.path.abspath(__file__))
TARGET = 0.10

def cp(k, n, a=0.01):   # v13: 99% exact Clopper-Pearson intervals
    lo = 0.0 if k == 0 else Beta.ppf(a / 2, k, n - k + 1)
    hi = 1.0 if k == n else Beta.ppf(1 - a / 2, k + 1, n - k)
    return float(lo), float(hi)

def c50(c, s, n):
    x = np.log(c)
    def nll(p):
        z = np.clip(p[0] + p[1] * x, -30, 30); q = 1 / (1 + np.exp(-z))
        return -np.sum(s * np.log(q + 1e-12) + (n - s) * np.log(1 - q + 1e-12))
    best = min((minimize(nll, [-b * np.log(np.median(c)), b], method='Nelder-Mead') for b in (2, 5, 10, 20)), key=lambda r: r.fun)
    a, b = best.x
    return float(np.exp(-a / b)) if b > 0 else None

def main():
    rows = [json.loads(l) for l in open(os.path.join(HERE, 'results', 'trials.jsonl'))]
    g = collections.defaultdict(lambda: collections.defaultdict(list))
    gs = collections.defaultdict(lambda: collections.defaultdict(list))
    for r in rows:
        if r.get('ok') is not None:
            g[(r['name'], r['method'])][r['cov']].append(r['ok']); gs[(r['name'], r['method'], r['cov'])][r.get('set', 0)].append(r['ok'])
    rng = np.random.default_rng(0); out = {}; lines = []
    for (name, m), d in sorted(g.items()):
        cs = np.array(sorted(d)); n = np.array([len(d[c]) for c in cs]); s = np.array([sum(d[c]) for c in cs]); k = n - s
        pts = []
        for c, nn, kk in zip(cs, n, k):
            lo, hi = cp(kk, nn)
            per = {str(st): [len(v), len(v) - sum(v)] for st, v in sorted(gs[(name, m, c)].items())}
            pts.append(dict(cov=float(c), n=int(nn), fails=int(kk), fer=kk / nn, lo=lo, hi=hi, per_set=per))
        thr = None
        for i, p in enumerate(pts):
            if p['hi'] < TARGET and all(q['fer'] <= TARGET for q in pts[i:]): thr = p['cov']; break
        est = c50(cs, s, n) if s.sum() and k.sum() else None
        boot = []
        if est:
            for _ in range(500):
                sb = rng.binomial(n, s / n)
                if sb.sum() and (n - sb).sum():
                    v = c50(cs, sb, n)
                    if v: boot.append(v)
        ci = [float(np.percentile(boot, 2.5)), float(np.percentile(boot, 97.5))] if len(boot) > 50 else None
        out[f'{name}|{m}'] = dict(points=pts, cov_fer10=thr, cov_fer50=est, cov_fer50_ci=ci,
                                  note=None if s.sum() else 'never decoded on the grid')
        lines.append(f'{name:15s} {m:10s} FER<=10% at {thr if thr is not None else "---":>5}   FER=50% at '
                     + (f'{est:.2f} [{ci[0]:.2f}, {ci[1]:.2f}]' if est and ci else str(est)))
        for p in pts:
            lines.append(f'      c={p["cov"]:<6g} n={p["n"]:3d} fails={p["fails"]:3d} FER={p["fer"]:.3f} [{p["lo"]:.3f}, {p["hi"]:.3f}]')
    json.dump(out, open(os.path.join(HERE, 'results', 'summary.json'), 'w'), indent=1)
    open(os.path.join(HERE, 'results', 'summary.txt'), 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))

if __name__ == '__main__':
    main()
