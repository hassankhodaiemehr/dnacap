"""File-error-rate curves, 10% crossings and the pre-registered checks (P3-P5) for each scenario.
usage: python analyze.py A B C D  -> results/summary.json, results/summary.txt"""
import sys, os, json, collections, numpy as np
from scipy.stats import beta as Beta, binomtest
from scipy.optimize import minimize
HERE = os.path.dirname(os.path.abspath(__file__))

def cp(k, n, a=0.05):
    lo = 0.0 if k == 0 else Beta.ppf(a / 2, k, n - k + 1); hi = 1.0 if k == n else Beta.ppf(1 - a / 2, k + 1, n - k)
    return float(lo), float(hi)

def fit_logit(c, fails, n):
    x = np.log(c)
    def nll(p):
        z = np.clip(p[0] + p[1] * x, -30, 30); q = 1 / (1 + np.exp(-z))     # q = P(fail)
        return -np.sum(fails * np.log(q + 1e-12) + (n - fails) * np.log(1 - q + 1e-12))
    best = min((minimize(nll, [b * np.log(np.median(c)), -b], method='Nelder-Mead') for b in (2, 5, 10, 30)), key=lambda r: r.fun)
    a, b = best.x
    return None if b >= 0 else float(np.exp((np.log(0.1 / 0.9) - a) / b))

def crossing(c, fails, n, nboot=500, seed=0):
    est = fit_logit(c, fails, n); rng = np.random.default_rng(seed); bs = []
    if est is None or fails.sum() == 0 or (n - fails).sum() == 0: return est, None
    for _ in range(nboot):
        fb = rng.binomial(n, fails / n); v = fit_logit(c, fb, n)
        if v: bs.append(v)
    return est, ([float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))] if len(bs) > 50 else None)

if __name__ == '__main__':
    out = {}; lines = []
    for scen in sys.argv[1:]:
        f = os.path.join(HERE, 'results', f'trials_{scen}_test.jsonl')
        if not os.path.exists(f): continue
        P = json.load(open(os.path.join(HERE, f'predictions_{scen}.json')))
        rows = [json.loads(l) for l in open(f)]
        by = collections.defaultdict(lambda: collections.defaultdict(list)); okmap = {}
        for r in rows:
            by[r['method']][r['cov']].append(r['ok']); okmap[(r['method'], r['cov'], r['trial'])] = r['ok']
        res = {}
        for meth, d in by.items():
            cs = np.array(sorted(d)); n = np.array([len(d[c]) for c in cs]); fl = np.array([len(d[c]) - sum(d[c]) for c in cs])
            est, ci = crossing(cs, fl, n)
            res[meth] = dict(points=[dict(cov=float(c), n=int(nn), fails=int(k), fer=k / nn, ci=cp(k, nn)) for c, nn, k in zip(cs, n, fl)],
                             c10=est, c10_ci=ci)
        tb = [m for m in ('tbma', 'tbma_dd') if m in res and res[m]['c10']]
        tbest = min(tb, key=lambda m: res[m]['c10']) if tb else None
        ours = res.get('turbo', {})
        # paired comparison at the first coverage where ours passes (CP upper 95% < 10%)
        paired = None
        if tbest and ours:
            passing = [p['cov'] for p in ours['points'] if p['ci'][1] < 0.10]
            if passing:
                c0 = min(passing); ts = sorted({t for (m, c, t) in okmap if c == c0 and m == 'turbo'})
                b = sum(1 for t in ts if okmap[('turbo', c0, t)] and not okmap.get((tbest, c0, t), True))
                cc = sum(1 for t in ts if not okmap[('turbo', c0, t)] and okmap.get((tbest, c0, t), False))
                pv = binomtest(b, b + cc, 0.5, alternative='greater').pvalue if b + cc else 1.0
                paired = dict(cov=c0, ours_ok_tbma_fail=b, ours_fail_tbma_ok=cc, n=len(ts), p_mcnemar=float(pv))
        p3 = P['P3_c10_interval']; c10 = ours.get('c10'); ci = ours.get('c10_ci') or [c10, c10]
        checks = dict(
            P3=None if (p3 is None or c10 is None) else bool(ci[1] >= p3[0] and ci[0] <= p3[1]),
            P4_ours=None if c10 is None else bool(ci[1] >= P['P2_c_UB']),
            P4_tbma=None if not tbest else bool((res[tbest]['c10_ci'] or [res[tbest]['c10']] * 2)[1] >= P['P2_c_UB']),
            P5=None if not tbest or c10 is None else bool(c10 < res[tbest]['c10']))
        out[scen] = dict(predictions=dict(c_UB=P['P2_c_UB'], c_LB=P['P2_c_LB'], P3=p3, sha256=P['sha256']),
                         observed=dict(ours_c10=c10, ours_ci=ours.get('c10_ci'), tbma_setting=tbest,
                                       tbma_c10=res[tbest]['c10'] if tbest else None, tbma_ci=res[tbest]['c10_ci'] if tbest else None,
                                       saving=(1 - c10 / res[tbest]['c10']) if tbest and c10 else None),
                         paired=paired, checks=checks, curves=res, density=P['density'])
        o = out[scen]['observed']
        lines.append(f"{scen}: density {P['density']:.2f} | c_UB {P['P2_c_UB']} c_LB {P['P2_c_LB']} P3 {p3} | ours c10 {c10 and round(c10, 2)} "
                     f"{o['ours_ci'] and [round(x, 2) for x in o['ours_ci']]} | TBMA({tbest}) {o['tbma_c10'] and round(o['tbma_c10'], 2)} "
                     f"{o['tbma_ci'] and [round(x, 2) for x in o['tbma_ci']]} | saving {o['saving'] and round(100 * o['saving'])}% | checks {checks} | paired {paired}")
        for meth in res:
            lines.append('   ' + meth + ' ' + ' '.join(f"{p['cov']:g}:{p['fails']}/{p['n']}" for p in res[meth]['points']))
    json.dump(out, open(os.path.join(HERE, 'results', 'summary.json'), 'w'), indent=1)
    open(os.path.join(HERE, 'results', 'summary.txt'), 'w').write('\n'.join(lines) + '\n'); print('\n'.join(lines))
