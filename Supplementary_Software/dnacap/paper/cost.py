"""Cost frontier: synthesized-nucleotide-equivalents per stored bit as a function of the read/write cost ratio.
cost per bit = s (N+P) [1 + rho c] / (N (R(c) - idx(c)))   with rho = T q / s
s: synthesis cost per nt, q: sequencing cost per sequenced nt, T: number of full retrievals, c: mean reads per strand.
R(c): pool-level achievable density (measured AIRs, consensus only or consensus + joint), idx = (1-pi0) log2(M)/N.
"""
import json, numpy as np
import audit as AU
from pool import coverage_law

def rate_curve(r, w, cs, joint=True, kmax=60):
    rr = dict(r)
    if not joint: rr['air_soft'] = {}
    lo, _ = AU.curves(rr, kmax)
    out = []
    for c in cs:
        pi = coverage_law(w, c * r['full_frac'], kmax)
        out.append((float(pi @ lo), float(pi[0])))
    return out

def frontier(name, M=1e6, P=40, rhos=np.logspace(-7, 0, 57), cs=np.r_[np.arange(1, 10, 0.25), np.arange(10, 60, 1)]):
    r = AU.R[name]; w = AU.abundance(name); N = r['N']
    res = {}
    for joint in (False, True):
        rc = rate_curve(r, w, cs, joint)
        dens = np.array([R - (1 - p0) * np.log2(M) / N for R, p0 in rc])
        rows = []
        for rho in rhos:
            cost = (N + P) * (1 + rho * cs) / (N * np.maximum(dens, 1e-6))
            cost[dens <= 0.05] = np.inf
            k = int(np.argmin(cost)); rows.append(dict(rho=float(rho), cstar=float(cs[k]), density=float(dens[k]), cost=float(cost[k])))
        res['joint' if joint else 'consensus'] = rows
    return res

if __name__ == '__main__':
    out = {}
    for n in ['song_0d', 'meiser_unaged', 'antk_f1', 'lietard_capped', 'cnr', 'chandak0']:
        if n not in AU.R: continue
        out[n] = frontier(n)
        for rho in (1e-6, 1e-4, 1e-3, 1e-2, 1e-1):
            a = min(out[n]['consensus'], key=lambda t: abs(np.log(t['rho'] / rho))); b = min(out[n]['joint'], key=lambda t: abs(np.log(t['rho'] / rho)))
            print(n, f'rho={rho:g}', 'cons c*', a['cstar'], 'R', round(a['density'], 3), 'cost', round(a['cost'], 3), '| joint c*', b['cstar'], 'R', round(b['density'], 3),
                  'cost', round(b['cost'], 3), 'saving %', round(100 * (1 - b['cost'] / a['cost']), 1))
    json.dump(out, open('cost.json', 'w'))
