"""EM fit of position-dependent quaternary IDS channel from (reference, read) pairs."""
import ctypes, numpy as np, os
from math import log
HERE = os.path.dirname(os.path.abspath(__file__))
_f = ctypes.CDLL(os.path.join(HERE, 'libfit.so'))
_d = ctypes.POINTER(ctypes.c_double); _i = ctypes.POINTER(ctypes.c_int); _b = ctypes.POINTER(ctypes.c_byte)
_f.em_batch.restype = ctypes.c_double
MAP = {ord('A'): 0, ord('C'): 1, ord('G'): 2, ord('T'): 3}
def enc(s):
    a = np.frombuffer(s.encode(), np.uint8)
    lut = np.full(256, -1, np.int8)
    for k, v in MAP.items(): lut[k] = v
    return lut[a]

def D(a): return np.ascontiguousarray(a, np.float64).ctypes.data_as(_d)

class Data:
    def __init__(self, refs, pairs):
        """refs: list of strings (same length N); pairs: list of (ref_index, read_string)"""
        self.N = len(refs[0]); self.refs = np.ascontiguousarray(np.concatenate([enc(r) for r in refs]), np.int8)
        ys = [enc(y) for _, y in pairs]
        keep = [k for k, y in enumerate(ys) if (y >= 0).all()]
        self.idx = np.array([pairs[k][0] for k in keep], np.int32)
        ys = [ys[k] for k in keep]
        self.len = np.array([len(y) for y in ys], np.int32)
        self.off = np.concatenate([[0], np.cumsum(self.len)[:-1]]).astype(np.int32)
        self.y = np.ascontiguousarray(np.concatenate(ys), np.int8)
        self.R = len(ys)
    def subset(self, mask):
        o = Data.__new__(Data); o.N = self.N; o.refs = self.refs
        sel = np.nonzero(mask)[0]
        o.idx = self.idx[sel]; o.len = self.len[sel]
        parts = [self.y[self.off[k]:self.off[k] + self.len[k]] for k in sel]
        o.off = np.concatenate([[0], np.cumsum(o.len)[:-1]]).astype(np.int32)
        o.y = np.ascontiguousarray(np.concatenate(parts), np.int8); o.R = len(sel); return o

def estep(data, P, mode, accumulate=True):
    N = data.N
    c = {k: np.zeros(n) for k, n in [('ins', N + 1), ('slot', N + 1), ('del', N), ('sub', N), ('base', N), ('u', 4), ('K', 16)]}
    ll = np.empty(data.R)
    tot = _f.em_batch(N, mode, data.R, data.refs.ctypes.data_as(_b), data.idx.ctypes.data_as(_i), data.off.ctypes.data_as(_i),
                      data.len.ctypes.data_as(_i), data.y.ctypes.data_as(_b), D(P['g']), D(P['d']), D(P['s']), D(P['u']), D(P['K']),
                      *[c[k].ctypes.data_as(_d) for k in ['ins', 'slot', 'del', 'sub', 'base', 'u', 'K']], ll.ctypes.data_as(_d), int(accumulate))
    return tot, ll, c

def init(N, g=0.01, d=0.01, s=0.01, trailing=True):
    gg = np.full(N + 1, g);
    if not trailing: gg[N] = 0.0
    K = (np.ones((4, 4)) - np.eye(4)) / 3
    return dict(g=gg, d=np.full(N, d), s=np.full(N, s), u=np.full(4, .25), K=K.ravel())

def mstep(c, P, mode, positional=True, free_u=True, free_K=True, trailing=True, smooth=0.0):
    N = len(P['d'])
    if positional:
        ins, slot, de, su, ba = c['ins'], c['slot'], c['del'], c['sub'], c['base']
        if smooth:  # simple binomial smoothing of positional counts
            ker = np.exp(-0.5 * (np.arange(-3 * smooth, 3 * smooth + 1) / smooth) ** 2); ker /= ker.sum()
            sm = lambda a: np.convolve(np.pad(a, len(ker) // 2, mode='edge'), ker, mode='valid')
            ins, slot, de, su, ba = map(sm, (ins, slot, de, su, ba))
    else:
        ins = np.full(N + 1, c['ins'][:N].sum() / N); slot = np.full(N + 1, c['slot'][:N].sum() / N)
        ins[N] = c['ins'][N]; slot[N] = c['slot'][N]
        de = np.full(N, c['del'].sum()); su = np.full(N, c['sub'].sum()); ba = np.full(N, c['base'].sum())
    g = ins / (ins + slot) if mode == 0 else ins / slot
    if not trailing: g[N] = 0.0
    Q = dict(g=np.clip(g, 1e-9, 0.9), d=np.clip(de / ba, 1e-9, 0.9), s=np.clip(su / ba, 1e-9, 0.9))
    Q['u'] = c['u'] / c['u'].sum() if free_u else np.full(4, .25)
    if free_K:
        K = c['K'].reshape(4, 4) + 1e-12; np.fill_diagonal(K, 0); K = K / K.sum(1, keepdims=True); Q['K'] = K.ravel()
    else: Q['K'] = P['K']
    return Q

def fit(data, mode=1, iters=30, tol=1e-4, verbose=False, **kw):
    P = init(data.N, trailing=kw.get('trailing', True))
    prev = -np.inf
    for it in range(iters):
        tot, ll, c = estep(data, P, mode)
        P = mstep(c, P, mode, **kw)
        if verbose: print(it, tot / data.R, flush=True)
        if tot - prev < tol * data.R: break
        prev = tot
    tot, ll, _ = estep(data, P, mode, accumulate=False)
    return P, tot, ll

def summary(P):
    return dict(pi=float(P['g'][:-1].mean()), pi_trail=float(P['g'][-1]), pd=float(P['d'].mean()), ps=float(P['s'].mean()),
                u=P['u'].tolist(), K=np.asarray(P['K']).reshape(4, 4).round(3).tolist())

_f.lq_batch.restype = None
def logq(data, P, mode, p=None):
    p = np.full(4, .25) if p is None else np.asarray(p, float)
    out = np.empty(data.R)
    _f.lq_batch(data.N, mode, data.R, data.off.ctypes.data_as(_i), data.len.ctypes.data_as(_i), data.y.ctypes.data_as(_b),
                D(P['g']), D(P['d']), D(P['s']), D(P['u']), D(P['K']), D(p), out.ctypes.data_as(_d))
    return out
def air(data, P, mode, p=None):
    """auxiliary-channel information rate per nt (bits): mean of [log W'(y|x) - log q'(y)]/N - with x ~ references"""
    _, lw, _ = estep(data, P, mode, accumulate=False); lq = logq(data, P, mode, p)
    z = (lw - lq) / np.log(2) / data.N
    return float(z.mean()), float(z.std(ddof=1) / np.sqrt(len(z))), z
