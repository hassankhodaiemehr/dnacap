"""Python wrapper for the quaternary IDS strand channel (ids.c)."""
import ctypes, os, itertools, numpy as np
from math import log, lgamma

HERE = os.path.dirname(os.path.abspath(__file__))
_lib = ctypes.CDLL(os.path.join(HERE, 'libids.so'))
_c8 = ctypes.POINTER(ctypes.c_int8); _ci = ctypes.POINTER(ctypes.c_int); _cd = ctypes.POINTER(ctypes.c_double)
D = ctypes.c_double; I = ctypes.c_int
_lib.log_W.restype = D; _lib.log_W.argtypes = [I, _c8, I, _c8, D, D, D]
_lib.log_q.restype = D; _lib.log_q.argtypes = [I, I, _c8, D, I, D, D, D]
_lib.log_q2.restype = D; _lib.log_q2.argtypes = [I, I, _c8, I, _c8, D, I, D, D, D]
_lib.batch_logW.restype = None; _lib.batch_logW.argtypes = [I, I, _c8, _ci, _ci, _c8, D, D, D, _cd]
_lib.batch_logq.restype = None; _lib.batch_logq.argtypes = [I, I, _ci, _ci, _c8, D, I, D, D, D, _cd]
LN2 = log(2.0)

def p8(a): return np.ascontiguousarray(a, dtype=np.int8).ctypes.data_as(_c8)

def logW(x, y, ch): return _lib.log_W(len(x), p8(x), len(y), p8(y) if len(y) else p8(np.zeros(1)), *ch)
def logq(N, y, p, h, ch): return _lib.log_q(N, len(y), p8(y) if len(y) else p8(np.zeros(1)), p, h, *ch)
def logq2(N, y1, y2, p, h, ch):
    z = np.zeros(1, np.int8)
    return _lib.log_q2(N, len(y1), p8(y1 if len(y1) else z), len(y2), p8(y2 if len(y2) else z), p, h, *ch)

# ---------------- source ----------------
def source_logp(x, p, h):
    """natural log of P(X=x) for the change chain (p, h)"""
    lp = log(0.25); r = 1
    for i in range(1, len(x)):
        if x[i] == x[i - 1]:
            if h and r >= h: return -np.inf
            lp += log(1 - p); r += 1
        else:
            lp += log(1.0 / 3) if (h and r >= h) else log(p / 3); r = 1
    return lp

def sample_source(N, p, h, n, rng):
    X = np.empty((n, N), np.int8); X[:, 0] = rng.integers(0, 4, n)
    r = np.ones(n, int)
    for i in range(1, N):
        forced = (r >= h) if h else np.zeros(n, bool)
        change = forced | (rng.random(n) < p)
        shift = rng.integers(1, 4, n)
        X[:, i] = np.where(change, (X[:, i - 1] + shift) % 4, X[:, i - 1])
        r = np.where(change, 1, r + 1)
    return X

def channel(x, ch, rng):
    """returns output y and event counts (I, D, S)"""
    pi, pd, ps = ch; out = []; I_ = D_ = S_ = 0
    for b in x:
        if rng.random() < pi: out.append(rng.integers(0, 4)); I_ += 1
        u = rng.random()
        if u < pd: D_ += 1
        elif u < pd + ps: out.append((b + rng.integers(1, 4)) % 4); S_ += 1
        else: out.append(b)
    return np.array(out, np.int8), I_, D_, S_

def channel_batch(X, ch, rng):
    """vectorised channel for a batch; returns list of outputs and counts arrays"""
    pi, pd, ps = ch; n, N = X.shape
    ins = rng.random((n, N)) < pi; insb = rng.integers(0, 4, (n, N))
    u = rng.random((n, N)); dele = u < pd; sub = (u >= pd) & (u < pd + ps)
    Xs = np.where(sub, (X + rng.integers(1, 4, (n, N))) % 4, X)
    Ys = []
    for t in range(n):
        seq = np.stack([insb[t], Xs[t]], 1).ravel()
        keep = np.stack([ins[t], ~dele[t]], 1).ravel()
        Ys.append(seq[keep].astype(np.int8))
    return Ys, ins.sum(1), dele.sum(1), sub.sum(1)
