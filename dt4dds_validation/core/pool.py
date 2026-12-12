"""Pool-level rates: empirical abundance thinning, dropouts, index cost (Weinberger-Merhav form)."""
import numpy as np
from scipy.stats import poisson

def coverage_law(w, c, kmax=200):
    """pi_c(k) = mean_j Pois(k; c w_j), w = relative abundances (mean 1)."""
    k = np.arange(kmax + 1)
    w = np.asarray(w, float); w = w / w.mean()
    # group abundances for speed
    hist, edges = np.histogram(w, bins=400)
    mids = 0.5 * (edges[1:] + edges[:-1]); fr = hist / hist.sum()
    pz = (w == 0).mean()
    pi = np.zeros(kmax + 1)
    for m, f in zip(mids, fr):
        if f > 0: pi += f * poisson.pmf(k, c * m)
    pi = (1 - pz) * pi / pi.sum() if pz < 1 else pi
    pi[0] += pz
    return pi

def pool_rate(curve, pi):
    """curve: dict k -> per-nt rate (nondecreasing; k beyond max uses last value)."""
    ks = sorted(curve); out = 0.0; best = 0.0; j = 0
    for k in range(1, len(pi)):
        while j < len(ks) and ks[j] <= k: best = max(best, curve[ks[j]]); j += 1
        out += pi[k] * best
    return out

def index_cost(M, N, pi0):
    return (1 - pi0) * np.log2(M) / N
