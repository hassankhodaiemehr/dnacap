"""Confidence bounds for the block rate I(X^N;Y)/N of the quaternary IDS strand channel.

Z = -log2 P(X|Y) = f(X) - log2 W_X(Y) + log2 q(Y), with f = -log2 p(X).
Range (new, replaces the embedding-count bound of the binary paper):
    0 <= Z <= g = f(X) + h(E),  h(E) = log2 B(|Y|) - log2 P(E),
where P(E) is the probability of the realized error path and
    B(m) = sum_D C(N,D) C(N,I) (pi/4)^I (1-pi)^(N-I) pd^D pc^(N-D),  I = D + m - N,
bounds q(y) <= max_x W_x(y).  E (counts I, D, S) is independent of X, so the law of g is
the convolution of two explicit laws and the truncation tail t(tau) = E(g - tau)^+ is exact.
"""
import numpy as np, json, sys, time, ctypes
from math import lgamma, log, log2, sqrt
from ids import _lib, p8, _ci, _cd, LN2, sample_source, channel_batch

def lc(n, k): return lgamma(n + 1) - lgamma(k + 1) - lgamma(n - k + 1)

# ---------------- law of f(X) = -log2 p(X) for the change chain ----------------
def f_law(N, p, h):
    """support (bits) and probabilities of f(X)."""
    a, b, c = -log2(1 - p) if p < 1 else np.inf, -log2(p / 3), log2(3)  # stay, free change, forced change
    if not h:
        k = np.arange(N)                                   # number of changes among N-1 steps
        lp = np.array([lc(N - 1, j) for j in k]) + k * log(p) + (N - 1 - k) * log(1 - p)
        return 2 + k * b + (N - 1 - k) * a, np.exp(lp)
    # DP over run length r (1..h) and counts (stays s, free changes c); forced = N-1-s-c
    P = np.zeros((h + 1, N, N)); P[1, 0, 0] = 1.0
    for i in range(1, N):
        Q = np.zeros_like(P)
        for r in range(1, h + 1):
            if r < h:
                Q[r + 1, 1:, :] += P[r, :-1, :] * (1 - p)        # stay
                Q[1, :, 1:] += P[r, :, :-1] * p                  # free change
            else:
                Q[1] += P[r]                                     # forced change
        P = Q
    tot = P.sum(0)
    s, cc = np.nonzero(tot)
    pr = tot[s, cc]
    fval = 2 + s * a + cc * b + (N - 1 - s - cc) * c
    return fval, pr

# ---------------- law of h(E) ----------------
def logB(N, m, ch):
    pi, pd, ps = ch; pc = 1 - pd - ps
    terms = []
    for Dn in range(0, N + 1):
        In = Dn + m - N
        if 0 <= In <= N:
            terms.append(lc(N, Dn) + lc(N, In) + In * log(pi / 4) + (N - In) * log(1 - pi) + Dn * log(pd) + (N - Dn) * log(pc))
    t = np.array(terms); mx = t.max()
    return (mx + log(np.exp(t - mx).sum())) / LN2

def h_law(N, ch, eps=1e-300):
    """support (bits) and probabilities of h(E); enumerates counts (I, D, S)."""
    pi, pd, ps = ch; pc = 1 - pd - ps
    LB = {m: logB(N, m, ch) for m in range(0, 2 * N + 1)}
    vals, prs = [], []
    lI = [lc(N, i) + i * log(pi) + (N - i) * log(1 - pi) for i in range(N + 1)]
    for i in range(N + 1):
        if lI[i] < -700: continue
        for d in range(N + 1):
            for s in range(N + 1 - d):
                lpDS = lgamma(N + 1) - lgamma(d + 1) - lgamma(s + 1) - lgamma(N - d - s + 1) + d * log(pd) + s * log(ps) + (N - d - s) * log(pc)
                lpr = lI[i] + lpDS
                if lpr < -700: continue
                logPE = (i * log(pi / 4) + (N - i) * log(1 - pi) + d * log(pd) + s * log(ps / 3) + (N - d - s) * log(pc)) / LN2
                vals.append(LB[N + i - d] - logPE); prs.append(np.exp(lpr))
    return np.array(vals), np.array(prs), LB

def tail(fv, fp, hv, hp, tau):
    """t(tau) = E (f + h - tau)^+ for independent f, h."""
    o = np.argsort(hv); hv, hp = hv[o], hp[o]
    cP = np.cumsum(hp[::-1])[::-1]; cPH = np.cumsum((hp * hv)[::-1])[::-1]
    t = 0.0
    for f, pf in zip(fv, fp):
        k = np.searchsorted(hv, tau - f, side='right')
        if k < len(hv): t += pf * (cPH[k] + (f - tau) * cP[k])
    return t

def choose_tau(fv, fp, hv, hp, N, eps=1e-9):
    lo, hi = 0.0, float(fv.max() + hv.max())
    if tail(fv, fp, hv, hp, 0.5 * hi) > eps * N: lo = 0.5 * hi
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if tail(fv, fp, hv, hp, mid) <= eps * N: hi = mid
        else: lo = mid
    return hi

def mp_dev(Zc, R, delta):
    n = len(Zc); L = log(2 / delta)
    return sqrt(2 * Zc.var(ddof=1) * L / n) + 7 * R * L / (3 * (n - 1))

FP_SLACK = 1e-9

# ---------------- sampling of Z ----------------
def sample_Z(N, p, h, ch, n, seed, chunk=2000):
    rng = np.random.default_rng(seed); Zs, Gs = [], []
    a = -log2(1 - p) if p < 1 else 0.0; b = -log2(p / 3); c3 = log2(3)
    pi, pd, ps = ch; pc = 1 - pd - ps
    LB = {}
    done = 0
    while done < n:
        k = min(chunk, n - done)
        X = sample_source(N, p, h, k, rng)
        Ys, I_, D_, S_ = channel_batch(X, ch, rng)
        lens = np.array([len(y) for y in Ys], np.int32); off = np.concatenate([[0], np.cumsum(lens)[:-1]]).astype(np.int32)
        Ycat = np.concatenate(Ys) if lens.sum() else np.zeros(1, np.int8)
        lw = np.empty(k); lq = np.empty(k)
        _lib.batch_logW(k, N, p8(X), off.ctypes.data_as(_ci), lens.ctypes.data_as(_ci), p8(Ycat), pi, pd, ps, lw.ctypes.data_as(_cd))
        _lib.batch_logq(k, N, off.ctypes.data_as(_ci), lens.ctypes.data_as(_ci), p8(Ycat), p, h, pi, pd, ps, lq.ctypes.data_as(_cd))
        # f(X) in bits
        same = (X[:, 1:] == X[:, :-1])
        if h:
            # forced changes: change at step i when run length before it equals h
            f = np.full(k, 2.0)
            r = np.ones(k, int)
            for i in range(1, N):
                st = same[:, i - 1]; forced = r >= h
                f += np.where(st, a, np.where(forced, c3, b)); r = np.where(st, r + 1, 1)
        else:
            nch = (~same).sum(1); f = 2 + nch * b + (N - 1 - nch) * a
        Z = f + (lq - lw) / LN2
        for m in set(lens.tolist()):
            if m not in LB: LB[m] = logB(N, m, ch)
        logPE = (I_ * log(pi / 4) + (N - I_) * log(1 - pi) + D_ * log(pd) + S_ * log(ps / 3) + (N - D_ - S_) * log(pc)) / LN2
        g = f + np.array([LB[m] for m in lens]) - logPE
        Zs.append(Z); Gs.append(g); done += k
    return np.concatenate(Zs), np.concatenate(Gs)

def entropy_bits(N, p, h):
    fv, fp = f_law(N, p, h); return float((fv * fp).sum()), fv, fp

def interval(N, p, h, ch, Z, delta=1e-3, laws=None):
    HX, fv, fp = entropy_bits(N, p, h)
    hv, hp, _ = h_law(N, ch) if laws is None else laws
    tau = choose_tau(fv, fp, hv, hp, N); t = tail(fv, fp, hv, hp, tau)
    Zc = np.minimum(Z, tau)
    dev2 = mp_dev(Zc, tau, delta / 2); dev1 = mp_dev(Zc, tau, delta)
    return dict(n=len(Z), est=(HX - Z.mean()) / N, se=Z.std(ddof=1) / sqrt(len(Z)) / N,
                lo=(HX - Zc.mean() - dev2 - t) / N - FP_SLACK, hi=(HX - Zc.mean() + dev2) / N + FP_SLACK,
                lo1=(HX - Zc.mean() - dev1 - t) / N - FP_SLACK, tau_over_N=tau / N, tail=t / N, HX_over_N=HX / N,
                n_clipped=int((Z > tau).sum()))
