"""Per-dataset theory: exact small-block capacities (subadditive cap), uniqueness threshold, certified 1- and 2-read rates
for the fitted symmetric (constant-rate) model of every dataset."""
import json, sys, time, zlib, numpy as np
from math import log, log2
import theory as T
from ba_small import capacity
from certify import h_law, logB, interval, LN2, entropy_bits
from ids import logW, logq, logq2, sample_source, channel_batch
GRID = 0.02

def eta_law_k(N, ch, k):
    hv, hp, _ = h_law(N, ch)
    w = np.bincount(np.ceil(hv / GRID).astype(np.int64), weights=hp); out = w.copy()
    for _ in range(k - 1): out = np.convolve(out, w)
    v = np.nonzero(out > 0)[0]; return v * GRID, out[v]

def uniq_positional(m, N):
    """Theorem 2 for the symmetrised positional channel (uniform insertions and substitutions, geometric insertions):
    prod a_i * prod lam_i > P(L = n) - prod a_i, checked for prefixes n = 1..N (slots 0..n-1 plus the trailing slot)."""
    g = np.asarray(m['g']); d = np.asarray(m['d']); s = np.asarray(m['s']); geo = m.get('mode', 0) == 0
    best = 0
    for n in range(1, N + 1):
        gs = np.r_[g[:n], g[-1]]
        a = np.prod(1 - gs) * np.prod(1 - d[:n]); lam = np.prod(1 - 4 * (s[:n] / (1 - d[:n])) / 3)
        law = np.zeros(1); law[0] = 1
        for gi in gs:
            q = (1 - gi) * gi ** np.arange(12) if geo else np.array([1 - gi, gi]); law = np.convolve(law, q)
        for di in d[:n]: law = np.convolve(law, [di, 1 - di])
        PN = law[n]
        if a * lam > PN - a: best = n
        else: break
    return best

def certified(N, ch, n1, n2, seed):
    pi, pd, ps = ch; pc = 1 - pd - ps; p = 0.75
    rng = np.random.default_rng(seed)
    X = sample_source(N, p, 0, n1, rng); R1 = channel_batch(X, ch, rng); R2 = channel_batch(X, ch, rng)
    LBm = {}; Z = np.empty((2, n1)); Z[1] = np.nan
    for t in range(n1):
        x = X[t]; f = 2.0 * N
        y1 = R1[0][t]; y2 = R2[0][t]
        lw1 = logW(x, y1, ch)
        Z[0, t] = f + (logq(N, y1, p, 0, ch) - lw1) / LN2
        if t < n2:
            Z[1, t] = f + (logq2(N, y1, y2, p, 0, ch) - lw1 - logW(x, y2, ch)) / LN2
    out = {}
    for k in ((1, 2) if n2 > 0 else (1,)):
        z = Z[k - 1]; z = z[np.isfinite(z)]
        r = interval(N, p, 0, ch, z, laws=(*eta_law_k(N, ch, k), None))
        out[k] = {kk: float(v) for kk, v in r.items() if isinstance(v, (int, float, np.floating))}
    return out

if __name__ == '__main__':
    names = sys.argv[1].split(','); n1 = int(sys.argv[2]); n2 = int(sys.argv[3])
    res = json.load(open('theory_ds.json')) if len(sys.argv) > 4 else {}
    for nm in names:
        o = json.load(open(f'air_{nm}.json')); m = o['models']['paper_const']; N = o['N']
        ch = (m['pi'], m['pd'], m['ps']); t0 = time.time()
        cap = {}
        for n in (1, 2, 3, 4, 5):
            I, U, it, nr = capacity(n, ch); cap[n] = U
        q, r = divmod(N, 5)
        sub = (q * cap[5] + (cap[r] if r else 0)) / N
        Bk = {k: T.thmB(k, ch) for k in (1, 2, 3)}
        A = T.thmA(N, ch)
        Nst = uniq_positional(o['models']['geom_pos_full'] | {'g': o['models']['geom_pos_full']['g']}, N)
        Nsym = max([n for n in range(1, 2001) if T.uniq_ok(n, ch)] + [0]) if T.uniq_ok(1, ch) else 0
        cert = certified(N, ch, n1, n2, zlib.crc32(nm.encode()))
        res[nm] = dict(N=N, ch=ch, capn={k: v / k for k, v in cap.items()}, subcap=sub, B=Bk, thmA=A, Nstar_pos=Nst, Nstar_sym=Nsym,
                       cert=cert, seconds=time.time() - t0)
        print(nm, 'N', N, 'C5/5', round(cap[5] / 5, 4), 'subcap', round(sub, 4), 'B1', round(Bk[1], 4), 'thmA', round(A, 4),
              'cert1', round(cert[1]['lo'], 4), round(cert[1]['hi'], 4), 'cert2', (round(cert[2]['lo'], 4), round(cert[2]['hi'], 4)) if 2 in cert else None,
              'B2', round(Bk[2], 4), 'N*pos', Nst, 'N*sym', Nsym, 't', round(time.time() - t0), flush=True)
        json.dump(res, open('theory_ds.json', 'w'), indent=1)
