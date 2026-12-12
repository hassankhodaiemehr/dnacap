"""Soft joint-decoding AIR for k = 1, 2, 3 reads on real data (auxiliary channel = fitted paper model).
AIR_k = E[ sum_j log W'(y_j|x) - log q'_k(y_1..y_k) ] / N, q'_k(y^k) = sum_x 4^-N prod_j W'(y_j|x).
usage: air_soft.py name pairs n2 n3
"""
import sys, json, time, collections, ctypes, numpy as np
from ids import _lib, _c8, p8, logW, logq, logq2
_lib.log_q3.restype = ctypes.c_double
_lib.log_q3.argtypes = [ctypes.c_int, ctypes.c_int, _c8, ctypes.c_int, _c8, ctypes.c_int, _c8, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double]
def logq3(N, y1, y2, y3, ch):
    z = np.zeros(1, np.int8); f = lambda y: p8(y if len(y) else z)
    return _lib.log_q3(N, len(y1), f(y1), len(y2), f(y2), len(y3), f(y3), 0.75, *ch)
name, pf = sys.argv[1], sys.argv[2]; n2 = int(sys.argv[3]); n3 = int(sys.argv[4])
o = json.load(open(f'air_{name}.json')); m = o['models']['paper_const']; ch = (m['pi'], m['pd'], m['ps'])
refs = [l.strip() for l in open(pf + '.ref.fa') if not l.startswith('>')]; N = len(refs[0])
E = {c: i for i, c in enumerate('ACGT')}
enc = lambda s: np.array([E[c] for c in s], np.int8)
by = collections.defaultdict(list)
for l in open(pf):
    if l.startswith('#'): continue
    t = l.rstrip('\n').split('\t')
    if len(t) < 3 or t[2] == '1': by[int(t[0])].append(t[1])
rng = np.random.default_rng(7); t0 = time.time(); res = {}
for k, n in [(1, n2), (2, n2), (3, n3)]:
    if n <= 0: continue
    cl = [r for r, v in by.items() if len(v) >= k]
    cl = [cl[i] for i in rng.choice(len(cl), min(n, len(cl)), replace=False)]
    Z = []
    for r in cl:
        x = enc(refs[r]); v = by[r]; ys = [enc(v[i]) for i in rng.choice(len(v), k, replace=False)]
        lw = sum(logW(x, y, ch) for y in ys)
        lq = logq(N, ys[0], 0.75, 0, ch) if k == 1 else (logq2(N, ys[0], ys[1], 0.75, 0, ch) if k == 2 else logq3(N, *ys, ch))
        Z.append((lw - lq) / np.log(2) / N)
    Z = np.array(Z)
    res[k] = dict(air=float(Z.mean()), se=float(Z.std(ddof=1) / np.sqrt(len(Z))), n=len(Z))
    print(name, 'soft k', k, res[k], 't', round(time.time() - t0), flush=True)
o['air_soft'] = res
json.dump(o, open(f'air_{name}.json', 'w'))
