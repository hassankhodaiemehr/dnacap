"""Fitted-model capacity bracket for pools with ordered clusters (answers reassessment R5).
Both endpoints are evaluated under the same fitted positional channel W (data/<name>_s0 model of the decoding experiment)
and the same coverage law:
  U(c) = sum_k pi_c(k) (1/N) sum_i E c(M_i, m_i)              (genie upper bound, Theorem 1)
  L(c) = sum_k pi_c(k) max_{j<=k} [ (1/N) sum_i E I_u(M_i, m_i) - j*delta ]^+   (Theorem 1 lower bound, uniform input)
with m_i ~ Bin(k, 1-d_i), M_i the substitution channel of position i (deletion revealed by the genie), delta = Delta/N from
Table 1, and pi_c the abundance-model-A coverage law of the strand set (Poisson mixture over the read counts of its designs).
"""
import json, gzip, sys, numpy as np, itertools, math
from scipy.special import gammaln
def counts(m):
    return [c for c in itertools.product(range(m + 1), repeat=4) if sum(c) == m]
def pos_info(P, m, cache={}):
    """P: 4x4 channel matrix x->y. Returns (I_uniform, capacity) for m iid uses, outputs summarized by counts."""
    if m == 0: return 0.0, 0.0
    C = np.array(counts(m)); logmult = gammaln(m + 1) - gammaln(C + 1).sum(1)
    with np.errstate(divide='ignore'):
        lP = np.log(np.maximum(P, 1e-300))
    lW = logmult[None, :] + (C[None, :, :] * lP[:, None, :]).sum(2)     # x by outputs
    W = np.exp(lW)
    def I_of(p):
        q = p @ W
        with np.errstate(divide='ignore', invalid='ignore'):
            t = np.where(W > 0, W * (np.log2(np.maximum(W, 1e-300)) - np.log2(np.maximum(q, 1e-300))[None, :]), 0)
        return float((p[:, None] * t).sum())
    Iu = I_of(np.full(4, 0.25))
    p = np.full(4, 0.25)
    for _ in range(300):                                   # Blahut-Arimoto
        q = p @ W
        D = (W * (np.log(np.maximum(W, 1e-300)) - np.log(np.maximum(q, 1e-300))[None, :])).sum(1)
        p = p * np.exp(D); p /= p.sum()
    q = p @ W; D = (W * (np.log2(np.maximum(W, 1e-300)) - np.log2(np.maximum(q, 1e-300))[None, :])).sum(1)
    cap_upper = float(D.max())                              # dual bound >= capacity
    return Iu, cap_upper
name, delta, N_ = sys.argv[1], float(sys.argv[2]), None
d = json.load(gzip.open(f'data/{name}_s0.json.gz', 'rt')); m = d['model']; N = d['N']
dd, ss, K = np.array(m['d']), np.array(m['s']), np.array(m['K'])
counts_reads = np.concatenate([[len(r) for r in json.load(gzip.open(f'data/{name}_s{s}.json.gz', 'rt'))['reads']] for s in range(5)])
w = counts_reads / counts_reads.mean()
KMAX = 40
# per-position quantities for m = 0..KMAX, bucket positions by rounded s to save time
uniq = {}
Ik = np.zeros((KMAX + 1, N)); Ck = np.zeros((KMAX + 1, N))
for i in range(N):
    key = round(float(ss[i]), 5)
    if key not in uniq:
        P = (1 - ss[i]) * np.eye(4) + ss[i] * K
        uniq[key] = [pos_info(P, mm) for mm in range(KMAX + 1)]
    for mm in range(KMAX + 1): Ik[mm, i], Ck[mm, i] = uniq[key][mm]
from scipy.stats import binom
def per_k(k):
    I = C = 0.0
    for i in range(N):
        pm = binom.pmf(np.arange(k + 1), k, 1 - dd[i])
        I += pm @ Ik[:k + 1, i]; C += pm @ Ck[:k + 1, i]
    return I / N, C / N
lowk = [0.0]; upk = [0.0]
for k in range(1, KMAX + 1):
    I, C = per_k(k); lowk.append(max(lowk[-1], I - k * delta)); upk.append(C)
from scipy.stats import poisson
out = {}
for c in (2, 3, 5, 10):
    pk = np.array([poisson.pmf(k, c * w).mean() for k in range(KMAX + 1)]); tail = 1 - pk.sum()
    U = float(pk @ np.array(upk) + 2 * tail); L = float(pk @ np.array(lowk))
    out[c] = dict(L=L, U=U, width=U - L, tail=float(tail))
    print(name, c, round(L, 4), round(U, 4), round(U - L, 4), f'tail {tail:.1e}', flush=True)
json.dump(out, open(f'bracket_{name}.json', 'w'), indent=1)
