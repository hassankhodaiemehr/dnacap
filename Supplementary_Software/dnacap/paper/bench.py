"""Runtime benchmarks (single thread) for the computational kernels."""
import os
os.environ['OMP_NUM_THREADS'] = '1'
import time, json, ctypes, numpy as np
from ids import logW, logq, logq2, sample_source, channel_batch, _lib, _c8, p8
from ba_small import capacity
_lib.log_q3.restype = ctypes.c_double
_lib.log_q3.argtypes = [ctypes.c_int, ctypes.c_int, _c8, ctypes.c_int, _c8, ctypes.c_int, _c8, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double]
def logq3(N, a, b, c, ch):
    return _lib.log_q3(N, len(a), p8(a), len(b), p8(b), len(c), p8(c), 0.75, *ch)
ch = (0.002, 0.007, 0.007); chn = (0.02, 0.02, 0.02)
rng = np.random.default_rng(0); out = {}
def tm(f, reps):
    t = time.perf_counter()
    for _ in range(reps): f()
    return (time.perf_counter() - t) / reps
for name, c_ in (('array', ch), ('nanopore', chn)):
    rows = []
    for N in (50, 100, 150, 200, 300):
        X = sample_source(N, 0.75, 0, 3, rng); Y = [channel_batch(X, c_, rng)[0] for _ in range(3)]
        x, y1, y2, y3 = X[0], Y[0][0], Y[1][0], Y[2][0]
        r = dict(N=N, W=tm(lambda: logW(x, y1, c_), 50), q1=tm(lambda: logq(N, y1, 0.75, 0, c_), 50),
                 q2=tm(lambda: logq2(N, y1, y2, 0.75, 0, c_), 3 if N <= 150 else 1))
        if N <= 100: r['q3'] = tm(lambda: logq3(N, y1, y2, y3, c_), 1)
        rows.append(r); print(name, r, flush=True)
    out[name] = rows
ba = []
for n in (1, 2, 3, 4, 5):
    t = time.perf_counter(); I, U, it, nr = capacity(n, ch); ba.append(dict(n=n, seconds=time.perf_counter() - t, orbits=nr, inputs=4 ** n, outputs=(4 ** (2 * n + 1) - 1) // 3))
    print(ba[-1], flush=True)
out['ba'] = ba
# EM fit and detection throughput
from fitids import Data, estep, init
N = 110; X = sample_source(N, 0.75, 0, 5000, rng); Ys = channel_batch(X, chn, rng)[0]
refs = [''.join('ACGT'[b] for b in x) for x in X]; pairs = [(k, ''.join('ACGT'[b] for b in y)) for k, y in enumerate(Ys)]
d = Data(refs, pairs); P = init(N)
t = time.perf_counter(); estep(d, P, 0); out['em_per_read'] = (time.perf_counter() - t) / d.R
from decode_demo import Model, detect, detect_pairs
m = Model(dict(mode=0, g=np.r_[np.full(N, .02), .02], d=np.full(N, .02), s=np.full(N, .02), u=[.25] * 4, K=((np.ones((4, 4)) - np.eye(4)) / 3).tolist()))
ys = [y.astype(np.int8) for y in Ys[:2000]]
t = time.perf_counter(); detect(m, N, ys, list(range(2000)), np.full(2000 * N * 4, .25)); out['detect_per_read'] = (time.perf_counter() - t) / 2000
Y2 = channel_batch(X[:50], chn, rng)[0]
t = time.perf_counter(); detect_pairs(m, N, [(ys[i], Y2[i].astype(np.int8)) for i in range(50)], np.full((50, N, 4), .25)); out['detect_pair'] = (time.perf_counter() - t) / 50
print({k: v for k, v in out.items() if not isinstance(v, list)}, flush=True)
json.dump(out, open('bench.json', 'w'), indent=1)
