"""Closed-form bounds for a general (fitted) quaternary IDS strand channel.

Channel: slots 0..N (slot i before base i, slot N after the last base); slot i carries a random number of
inserted bases (mode 'single': Bernoulli(g_i); mode 'geom': P(n)=(1-g_i) g_i^n), each ~ u; base i is deleted
w.p. d_i, otherwise output through the survivor matrix M_i = (pc_i I + s_i K)/(1-d_i) (K: zero diagonal,
rows sum to one). Errors independent of X and across positions.

Theorem G (lower bound, any i.i.d. input p):
  I(X;Y)/N >= [ H(L) - H(A) + sum_i (1-d_i) I(p;M_i) + rho(p) ] / N
  A = (insertion counts, deletion indicators), L = |Y|, rho = run-ambiguity term (see rho_gen).
Proposition U (upper bound, k reads, alignment genie):
  C^(k)/N <= (1/N) sum_i sum_m Bin(m; k, 1-d_i) c_m(M_i),  c_m(M) = capacity of m i.i.d. looks through M.
"""
import numpy as np
from math import lgamma, log, log2, exp
from scipy.optimize import minimize

def Hb(p):
    p = np.asarray(p, float); p = p[p > 0]; return float(-(p * np.log2(p)).sum())

def ins_law(g, mode, nmax):
    n = np.arange(nmax + 1)
    if mode == 'single': return np.array([1 - g, g] + [0.0] * (nmax - 1))
    return (1 - g) * g ** n

def length_law(P, mode, nmax=None):
    N = len(P['d']); nmax = nmax or 2 * N
    law = np.zeros(1); law[0] = 1.0; lo = 0          # law over L, offset lo (L = lo + index)
    for i in range(N + 1):
        q = ins_law(P['g'][i], mode, 12 if mode == 'geom' else 1)
        law = np.convolve(law, q)
        if i < N:
            d = P['d'][i]; law = np.convolve(law, [d, 1 - d]); lo += 0   # deletion contributes 0, survival +1
    return law  # index = L

def H_A(P, mode):
    N = len(P['d']); h = 0.0
    for i in range(N + 1):
        g = P['g'][i]
        if g <= 0: continue
        if mode == 'single': h += Hb([g, 1 - g])
        else: h += (-(1 - g) * log2(1 - g) - g * log2(g)) / (1 - g)      # entropy of geometric(n) = h2(g)/(1-g)
    return h + sum(Hb([d, 1 - d]) for d in P['d'])

def surv_matrices(P):
    K = np.asarray(P['K']).reshape(4, 4)
    out = []
    for d, s in zip(P['d'], P['s']):
        pc = 1 - d - s; out.append((pc * np.eye(4) + s * K) / (1 - d))
    return out

def mutual_info(p, M):
    q = p @ M
    return Hb(q) - sum(p[x] * Hb(M[x]) for x in range(4))

def rho_gen(P, mode, p, rmax=40):
    """sum over maximal runs (start a, length r>=2, base b) of P(run) [P_del H(w) + P_ins H(v)]  (bits)."""
    N = len(P['d']); d = np.asarray(P['d']); s = np.asarray(P['s']); g = np.asarray(P['g']); u = np.asarray(P['u'])
    pc = 1 - d - s
    e0 = 1 - g                                          # P(no insertion in slot)
    e1 = g if mode == 'single' else g * (1 - g)        # P(exactly one insertion)
    tot = 0.0
    for b in range(4):
        pb = p[b]
        if pb <= 0: continue
        for a in range(N):
            for r in range(2, min(rmax, N - a) + 1):
                pr = pb ** r * ((1 - pb) if a > 0 else 1.0) * ((1 - pb) if a + r < N else 1.0)
                if pr < 1e-14: break
                idx = np.arange(a, a + r)
                pcs = pc[idx]; P_all = np.prod(pcs)
                inner = np.prod(e0[a + 1:a + r])
                w = d[idx] * (P_all / pcs) * inner                  # one deletion, others kept, no interior insertion
                slots = e0[a:a + r]; v = e1[a:a + r] * u[b] * (np.prod(slots) / slots) * P_all   # one insertion of b
                for z in (w, v):
                    Z = z.sum()
                    if Z > 0: tot += pr * Z * Hb(z / Z)
    return tot

def thmG(P, mode, p=None, optimize=False, with_rho=True):
    N = len(P['d']); Ms = surv_matrices(P); d = np.asarray(P['d'])
    L = length_law(P, mode); HL = Hb(L); HA = H_A(P, mode)
    def val(p, rho=True):
        return (HL - HA + sum((1 - d[i]) * mutual_info(p, Ms[i]) for i in range(N)) + (rho_gen(P, mode, p) if (rho and with_rho) else 0.0)) / N
    if p is None: p = np.full(4, .25)
    if optimize:
        f = lambda z: -val(np.exp(z) / np.exp(z).sum(), rho=False)
        z = minimize(f, np.zeros(4), method='Nelder-Mead', options=dict(xatol=1e-6, fatol=1e-10)).x
        p = np.exp(z) / np.exp(z).sum()
    return dict(lb=val(p), p=p.tolist(), HL=HL / N, HA=HA / N, surv=sum((1 - d[i]) * mutual_info(p, Ms[i]) for i in range(N)) / N,
                rho=(rho_gen(P, mode, p) / N if with_rho else 0.0))

# ---------- m-look capacity of a 4-ary DMC via types + Blahut-Arimoto ----------
def compositions(m):
    out = []
    for a in range(m + 1):
        for b in range(m - a + 1):
            for c in range(m - a - b + 1): out.append((a, b, c, m - a - b - c))
    return np.array(out)

def c_m(M, m, iters=3000, tol=1e-12):
    if m == 0: return 0.0
    T = compositions(m)
    lm = np.array([lgamma(m + 1) - sum(lgamma(t + 1) for t in row) for row in T])
    LM = np.log(np.clip(M, 1e-300, None))
    W = np.exp(lm[None, :] + LM @ T.T)                     # W[x, type]
    W = W / W.sum(1, keepdims=True)
    p = np.full(4, .25)
    for _ in range(iters):
        q = p @ W
        D = np.sum(np.where(W > 0, W * np.log(np.where(W > 0, W, 1) / np.where(q > 0, q, 1)[None, :]), 0), 1)
        pn = p * np.exp(D); pn /= pn.sum()
        if np.abs(pn - p).max() < tol: p = pn; break
        p = pn
    q = p @ W
    D = np.sum(np.where(W > 0, W * np.log(np.where(W > 0, W, 1) / np.where(q > 0, q, 1)[None, :]), 0), 1)
    return float(D.max() / log(2))        # max_x D(W_x||q) >= C (dual upper bound; equal at convergence)

def binpmf(n, p):
    return np.array([exp(lgamma(n + 1) - lgamma(k + 1) - lgamma(n - k + 1) + (k * log(p) if k else 0) + ((n - k) * log(1 - p) if n - k else 0)) for k in range(n + 1)])

def ub_k(P, k, mmax_exact=24, group=1e-4):
    """alignment-genie upper bound per nt for k reads; positions with nearly identical (d,s) share c_m values."""
    Ms = surv_matrices(P); d = np.asarray(P['d']); N = len(d)
    cache = {}
    tot = 0.0
    for i in range(N):
        key = (round(d[i] / group), round(P['s'][i] / group))
        bm = binpmf(k, 1 - d[i]); acc = 0.0
        for m in range(k + 1):
            if bm[m] < 1e-15: continue
            if m > mmax_exact: c = 2.0
            else:
                ck = key + (m,)
                if ck not in cache: cache[ck] = c_m(Ms[i], m)
                c = cache[ck]
            acc += bm[m] * c
        tot += acc
    return tot / N

if __name__ == '__main__':
    # consistency check with Theorem 1 (uniform symmetric, single insertion, no trailing slot)
    import theory
    N = 60; ch = (0.02, 0.05, 0.03)
    P = dict(g=np.r_[np.full(N, ch[0]), 0.0], d=np.full(N, ch[1]), s=np.full(N, ch[2]), u=np.full(4, .25),
             K=((np.ones((4, 4)) - np.eye(4)) / 3).ravel())
    print('thmG', thmG(P, 'single')['lb'], 'thmA', theory.thmA(N, ch))
    print('ubk', [round(ub_k(P, k), 5) for k in (1, 2, 4)], 'thmB', [round(theory.thmB(k, ch), 5) for k in (1, 2, 4)])

def Ip_m(M, m, p):
    """I(X; Z^m) for input p and m i.i.d. looks through M (bits)."""
    if m == 0: return 0.0
    T = compositions(m)
    lm = np.array([lgamma(m + 1) - sum(lgamma(t + 1) for t in row) for row in T])
    W = np.exp(lm[None, :] + np.log(np.clip(M, 1e-300, None)) @ T.T)
    # per-sequence probabilities: a type class with count vector t has multinomial weight; I = H(Z^m)-H(Z^m|X)
    # use sufficient statistic: I(X;Z^m) = I(X;T) since T is sufficient
    q = p @ W
    with np.errstate(divide='ignore', invalid='ignore'):
        D = np.where(W > 0, W * np.log2(W / q[None, :]), 0).sum(1)
    return float(p @ D)

def model_from_fit(m, N=None):
    P = dict(g=np.asarray(m['g']), d=np.asarray(m['d']), s=np.asarray(m['s']), u=np.asarray(m['u']), K=np.asarray(m['K']).ravel())
    return P, ('geom' if m['mode'] == 0 else 'single')

def sandwich(P, mode, ks=range(1, 31), p=None, mmax=30):
    """per-nt lower/upper bounds on C^(k)/N.  LB_k = [sum_i E_m I_p(Z^m) - k*Delta]/N, UB_k = sum_i E_m c_m / N."""
    N = len(P['d']); Ms = surv_matrices(P); d = np.asarray(P['d'])
    p = np.full(4, .25) if p is None else np.asarray(p)
    HL = Hb(length_law(P, mode)); HA = H_A(P, mode); rho = rho_gen(P, mode, p)
    Delta = (HA - HL - rho) / N
    cache_I, cache_C = {}, {}
    out = []
    for k in ks:
        lo = up = 0.0
        for i in range(N):
            key = (round(d[i], 4), round(P['s'][i], 4))
            bm = binpmf(k, 1 - d[i])
            for m in range(k + 1):
                if bm[m] < 1e-14: continue
                if m > mmax: Iv = Cv = 2.0
                else:
                    if key + (m,) not in cache_I:
                        cache_I[key + (m,)] = Ip_m(Ms[i], m, p); cache_C[key + (m,)] = c_m(Ms[i], m)
                    Iv, Cv = cache_I[key + (m,)], cache_C[key + (m,)]
                lo += bm[m] * Iv; up += bm[m] * Cv
        out.append(dict(k=k, lb=lo / N - k * Delta, ub=up / N))
    # monotonicity: C^(k) nondecreasing in k
    best = -1e9
    for o in out: best = max(best, o['lb']); o['lb_mono'] = best
    return dict(Delta=Delta, HL=HL / N, HA=HA / N, rho=rho / N, rows=out)
