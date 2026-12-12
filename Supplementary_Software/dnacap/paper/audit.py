"""Pool-level limits vs coverage, audit of reported systems, and strand-length design under decay."""
import json, numpy as np
from pool import coverage_law
import theory_gen as TG
NB = './data/nb/data_experimental/'
COVF = {'song_0d': 'Aging_Song/0d', 'meiser_unaged': 'Aging_Meiser/unaged', 'meiser_aged': 'Aging_Meiser/aged',
        'meiser_repaired': 'Aging_Meiser/repaired', 'antk_f1': 'Photolithographic_Antkowiak/File1',
        'lietard_normal': 'Photolithographic_Lietard/normal', 'lietard_capped': 'Photolithographic_Lietard/capped',
        'lietard_spaced': 'Photolithographic_Lietard/spaced', 'song_28d': 'Aging_Song/28d', 'song_56d': 'Aging_Song/56d',
        'song_70d': 'Aging_Song/70d', 'antk_f2': 'Photolithographic_Antkowiak/File2'}
R = {r['name']: r for r in json.load(open('results_all.json'))}

def abundance(name):
    if name in COVF:
        return np.loadtxt(NB + COVF[name] + '/analysis/coverage.tsv', skiprows=1, usecols=7)
    if name == 'cnr':
        cl = [0];
        for l in open('./data/ms/Clusters.txt'):
            if l.startswith('='): cl.append(0)
            elif l.strip(): cl[-1] += 1
        return np.array(cl[1:], float)
    PP = './data/proc/' + name + '.pp'
    SUB = {'organick': 6000, 'song_0d': 8000}
    import os
    if os.path.exists(PP):
        nref = sum(1 for l in open(PP + '.ref.fa') if l.startswith('>'))
        cnt = np.zeros(nref)
        for l in open(PP):
            if not l.startswith('#'): cnt[int(l.split('\t', 1)[0])] += 1
        if name in SUB:
            sub = np.random.default_rng(0).choice(nref, SUB[name], replace=False); cnt = cnt[sub]
        return cnt
    return None

def curves(r, kmax=60):
    """lower curve (monotone measured AIRs, soft where available) and upper curve U_k (model) for k = 0..kmax"""
    lo = np.zeros(kmax + 1); best = 0.0
    meas = {}
    for d in (r['air_hard'], r['air_soft']):
        for k, v in d.items(): meas[int(k)] = max(meas.get(int(k), 0), v)
    for k in range(1, kmax + 1):
        if k in meas: best = max(best, meas[k])
        lo[k] = best
    ub = {int(k): v for k, v in r['ub'].items()}
    up = np.zeros(kmax + 1)
    for k in range(1, kmax + 1):
        kk = min([x for x in ub if x >= k], default=None)
        up[k] = ub[kk] if kk is not None else 2.0
    return lo, up

def pool(r, w, c, f=None, kmax=60):
    f = r['full_frac'] if f is None else f
    pi = coverage_law(w, c * f, kmax)
    lo, up = curves(r, kmax)
    pi_up = coverage_law(w, c, kmax)   # upper bound: every read usable
    return dict(lo=float(pi @ lo), up=float(pi_up @ up), pi0=float(pi[0]), pi0_up=float(pi_up[0]))

if __name__ == '__main__':
    out = {}
    cs = [1, 1.5, 2, 3, 4, 5, 6, 8, 10, 15, 20, 30, 50]
    for n, r in R.items():
        w = abundance(n)
        if w is None: w = abundance('song_0d') if r['group'] == 'array' else np.ones(1000)
        out[n] = {c: pool(r, w, c) for c in cs}
        print(n, [(c, round(v['lo'], 3), round(v['up'], 3)) for c, v in out[n].items()][:8])
    lit = json.load(open('lit.json')); audit = []
    ARR = [n for n in ('song_0d', 'organick', 'meiser_unaged') if n in R]
    for L in lit:
        proxies = ARR if L['proxy'] == 'array' else [L['proxy']]
        los, ups = [], []
        for prox in proxies:
            r = R[prox]; w = abundance(prox)
            p = pool(r, w, L['cov'])
            los.append(p['lo'] - (1 - p['pi0']) * np.log2(L['M']) / L['N']); ups.append(p['up'] - (1 - p['pi0_up']) * np.log2(L['M']) / L['N'])
        a = dict(L, proxy_used=('array' if L['proxy'] == 'array' else L['proxy']), lim_lo_idx=min(los), lim_up_idx=max(ups),
                 up_min=min(ups), eff_up_idx=L['R'] / max(ups), eff_hi=L['R'] / min(ups))
        audit.append(a)
        print(f"{L['work']:28s} R={L['R']:.3f} c={L['cov']:6.1f} limits {a['lim_lo_idx']:.3f}-{a['lim_up_idx']:.3f} eff {a['eff_up_idx']:.2f}-{a['eff_hi']:.2f}")
    json.dump(dict(pool=out, audit=audit), open('audit.json', 'w'), indent=1)

def design(r, w, lam, c, N0=110, P=40, D=8e9, Ns=range(30, 401, 5)):
    """net bits per synthesized nucleotide vs payload length N; the usable-read fraction measured at payload N0
    is extrapolated as f(N) = f(N0) exp(-lam (N - N0)), lam = measured per-nt hazard of the fragment-length survival."""
    lo, _ = curves(r, 60); out = []
    for N in Ns:
        f = min(1.0, r['full_frac'] * np.exp(-lam * (N - N0)))
        pi = coverage_law(w, c * f, 60)
        M = D / (1.8 * N)
        rate = (pi @ lo - (1 - pi[0]) * np.log2(M) / N) * N / (N + P)
        out.append((N, float(rate)))
    return out

LAM = {'meiser_unaged': np.log(.943 / .491) / 110, 'meiser_repaired': np.log(.746 / .057) / 110, 'meiser_aged': np.log(.550 / .014) / 110}
def run_design():
    res = {}
    for n, lam in LAM.items():
        r = R[n]; w = abundance(n)
        for c in [3, 10, 30]:
            cur = design(r, w, lam, c); best = max(cur, key=lambda t: t[1])
            res[f'{n}_{c}'] = dict(curve=cur, Nstar=best[0], Rstar=best[1], lam=lam)
            print(n, 'lam', round(lam, 4), 'c', c, 'N*', best[0], 'R*', round(best[1], 3), 'R(110)', round(dict(cur)[110], 3))
    return res
