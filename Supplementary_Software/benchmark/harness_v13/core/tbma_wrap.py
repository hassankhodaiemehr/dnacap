"""Python wrapper for Trellis BMA (tbma.c)."""
import ctypes, os, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
_L = ctypes.CDLL(os.path.join(HERE, 'libtbma.so')); _L.tbma_batch.restype = None
_d = ctypes.POINTER(ctypes.c_double); _i = ctypes.POINTER(ctypes.c_int); _b = ctypes.POINTER(ctypes.c_byte)
_c = ctypes.c_int; _f = ctypes.c_double
_L.tbma_batch.argtypes = [_c, _c, _c, _i, _i, _i, _b] + [_d] * 6 + [_f] * 4 + [_d]
D = lambda a: np.ascontiguousarray(a, np.float64).ctypes.data_as(_d)
ENC = np.full(256, -1, np.int8)
for c, v in zip(b'ACGT', range(4)): ENC[c] = v
BETA = dict(bb=1.0, bi=0.0, be=1.0, bo=1.0)

def tbma(model, N, reads, prior, **kw):
    """reads: list (per cluster) of lists of strings; prior: (S,N,4). Returns posteriors U (S,N,4)."""
    p = dict(BETA, **kw); S = len(reads)
    ys = [ENC[np.frombuffer(r.encode(), np.uint8)] for rs in reads for r in rs]
    ys = [y if (y >= 0).all() else np.where(y >= 0, y, 0).astype(np.int8) for y in ys]
    lens = np.array([len(y) for y in ys] or [0], np.int32)[:len(ys)]
    off = np.concatenate([[0], np.cumsum(lens)[:-1]]).astype(np.int32) if len(ys) else np.zeros(0, np.int32)
    rstart = np.concatenate([[0], np.cumsum([len(rs) for rs in reads])]).astype(np.int32)
    yc = np.ascontiguousarray(np.concatenate(ys) if ys else np.zeros(1, np.int8), np.int8)
    U = np.empty(S * N * 4)
    _L.tbma_batch(N, model.mode, S, rstart.ctypes.data_as(_i), off.ctypes.data_as(_i), np.ascontiguousarray(lens).ctypes.data_as(_i),
                  yc.ctypes.data_as(_b), D(model.g), D(model.d), D(model.s), D(model.u), D(model.K),
                  D(np.ascontiguousarray(prior).reshape(-1)), p['bb'], p['bi'], p['be'], p['bo'], U.ctypes.data_as(_d))
    return U.reshape(S, N, 4)
