"""Block lower bound (Aliasgari, Theorem 3/Corollary 1) for the constant-rate symmetric reference channel, uniform input.
T1[r] = sum_i (1-d) I(U;M) + H(L) - H(A) + r ;  rho  : run-ambiguity term (Lemma 1);
rho_I = sum_t h(I_t) + sum_c [h(J_c) - h(J_c^-) - h(J_c^+)], blocks of 5 (last block 3 if N = 5m+3), windows 2+3.
h(J) from Eq. (1): h(J) = H(A_J) + E[#ins] H(u) + sum (1-d) H(M row) - E_x H(Y_J | X_J = x), computed exactly."""
import numpy as np, json, math, itertools, sys
from scipy.stats import binom
def h2(p): return 0.0 if p <= 0 or p >= 1 else -p*math.log2(p)-(1-p)*math.log2(1-p)
def Hvec(p): p = p[p > 0]; return float(-(p*np.log2(p)).sum())
def window_HY_given_x(x, pi, pd, ps):
    """exact output law of the window channel (slot before each base, Bernoulli(pi) insertions, uniform inserted base,
    deletion pd, substitution ps uniform among the other 3) for input x; returns H(Y|X=x)."""
    n = len(x); blocks = [np.array([1.0])]          # blocks[l]: probabilities of strings of length l (base-4 index)
    c = 1 - pd - ps
    def append(blocks, w):                          # w: length-4 weights of the appended base
        out = [b * 0 for b in blocks] + [None]
        for l, b in enumerate(blocks):
            nb = (b[:, None] * w[None, :]).ravel()
            out[l + 1] = nb if out[l + 1] is None else out[l + 1] + nb
        return out
    for i in range(n):
        ins = append(blocks, np.full(4, pi / 4))
        blocks = [ (1 - pi) * b + (ins[l] if l < len(ins) and ins[l] is not None else 0) for l, b in enumerate(blocks)] + ([ins[-1]] if ins[-1] is not None else [])
        w = np.full(4, ps / 3); w[x[i]] = c
        emit = append(blocks, w)
        blocks = [pd * b + (emit[l] if emit[l] is not None else 0) for l, b in enumerate(blocks)] + [emit[-1]]
    return sum(Hvec(b) for b in blocks)
def rgs(n):    # orbit representatives (restricted growth strings) with orbit sizes
    out = []
    def rec(pref, m):
        if len(pref) == n:
            k = max(pref) + 1; out.append((tuple(pref), math.perm(4, k))); return
        for v in range(min(m + 2, 4)): rec(pref + [v], max(m, v))
    rec([0], 0); return out
def h_window(n, pi, pd, ps):
    c = 1 - pd - ps; Mrow = np.array([c / (1 - pd)] + [ps / 3 / (1 - pd)] * 3)
    EH = sum(w * window_HY_given_x(x, pi, pd, ps) for x, w in rgs(n)) / 4 ** n
    return n * (h2(pi) + h2(pd)) + n * pi * 2 + n * (1 - pd) * Hvec(Mrow) - EH
def strand_terms(N, pi, pd, ps):
    c = 1 - pd - ps; Mrow = np.array([c / (1 - pd)] + [ps / 3 / (1 - pd)] * 3)
    IUM = 2 - Hvec(Mrow)
    HA = N * (h2(pi) + h2(pd))
    D = binom.pmf(np.arange(N + 1), N, pd); J = binom.pmf(np.arange(N + 1), N, pi)
    Lp = np.convolve(D[::-1], J)       # law of N - D + J  (index shift irrelevant for entropy)
    HL = Hvec(Lp)
    # rho(U): expected sum over maximal runs of length r>=2 of (W+V) log2 r, uniform i.i.d. input
    rho = 0.0; q = 0.25
    for r in range(2, N + 1):
        for a in range(1, N - r + 2):
            pr = 4 * q ** r * (1 - q) ** ((a > 1) + (a + r - 1 < N))
            W = r * pd * c ** (r - 1) * (1 - pi) ** (r - 1); V = r * pi * 0.25 * c ** r * (1 - pi) ** (r - 1)
            rho += pr * (W + V) * math.log2(r)
    return N * (1 - pd) * IUM, HL, HA, rho
P = json.load(open('params.json')); out = {}
for name, (lab, N, pi, pd, ps) in P.items():
    S, HL, HA, rho = strand_terms(N, pi, pd, ps)
    h = {n: h_window(n, pi, pd, ps) for n in (2, 3, 5)}
    m, r = divmod(N, 5)
    if r == 0: rhoI = m * h[5] + (m - 1) * (h[5] - h[2] - h[3])
    elif r == 3: rhoI = m * h[5] + h[3] + m * (h[5] - h[2] - h[3])
    else: raise SystemExit(f'N={N}')
    T1 = (S + HL - HA + rho) / N; TI = (S + HL - HA + rhoI) / N
    out[name] = dict(label=lab, N=N, T1_rho=T1, T1_rhoI=TI, gain=TI - T1, rho=rho, rhoI=rhoI, h=h, chain=(m - (r == 0)) * (h[5] - h[2] - h[3]))
    print(f"{lab:20s} N={N:3d} T1[rho]={T1:.4f} T1[rhoI]={TI:.4f} gain={TI-T1:.5f}  chain/strand={out[name]['chain']:.4f}", flush=True)
json.dump(out, open('block_lb.json', 'w'), indent=1)
