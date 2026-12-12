"""Tune Trellis BMA exponents on the calibration pool (designs known), so the baseline is at its best before testing.
usage: python tbma_tune.py SCENARIO COVERAGE -> calib/tbma_<S>.json (max of the BCJR-once AIR proxy 2 + E log2 U(x))"""
import sys, os, json, gzip, itertools, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, 'core'))
from dnastore import Pool
from decode_demo import Model
from tbma_wrap import tbma
scen, cov = sys.argv[1], float(sys.argv[2]); tag = f'{scen}_cal'
m = json.load(open(os.path.join(HERE, 'runs', tag, 'meta.json')))
pool = Pool(N=m['N'], S=m['S'], F=1, rate=m['rate'], pilot_every=m['pilot_every'], L_I=m['L_I'], seed=m['pool_seed'])
X = np.array([[ 'ACGT'.index(c) for c in l.strip()[m['L_I']:]] for l in open(os.path.join(HERE, 'runs', tag, 'designs.txt'))], np.int8)
cl = json.load(gzip.open(os.path.join(HERE, 'runs', tag, 'clusters.json.gz'), 'rt'))
reads_all = [cl.get(str(j), []) for j in range(m['S'])]; cbar = np.mean([len(r) for r in reads_all])
mm = json.load(open(os.path.join(HERE, 'calib', f'air_{scen}.json')))['models']['geom_pos_full']
model = Model(dict(mode=mm['mode'], g=mm['g'], d=mm['d'], s=mm['s'], u=mm['u'], K=np.asarray(mm['K']).ravel().tolist()))
ex = pool.decoder(0, dict(mode=mm['mode'], g=mm['g'], d=mm['d'], s=mm['s'], u=mm['u'], K=np.asarray(mm['K']).ravel().tolist()))
rng = np.random.default_rng(99); p = min(1, cov / cbar)
reads = [[r for r in rs if rng.random() < p] for rs in reads_all]
js = [j for j, r in enumerate(reads) if r]; msk = ~pool.pil; res = []
for be, bo in itertools.product([0.25, 0.5, 1.0], [0.5, 0.7, 1.0]):
    U = tbma(model, m['N'], reads, ex.pprior, bb=1.0, bi=0.0, be=be, bo=bo)[js]
    pt = np.take_along_axis(U, X[js][..., None].astype(np.int64), -1)[..., 0][:, msk]
    res.append(dict(be=be, bo=bo, air=float(2 + np.mean(np.log2(np.maximum(pt, 1e-12)))),
                    ser=float((U.argmax(-1) != X[js])[:, msk].mean())))
b = max(res, key=lambda r: r['air'])
json.dump(dict(bb=1.0, bi=0.0, be=b['be'], bo=b['bo']), open(os.path.join(HERE, 'calib', f'tbma_{scen}.json'), 'w'))
json.dump(res, open(os.path.join(HERE, 'calib', f'tbma_tune_{scen}.json'), 'w'), indent=1)
print(scen, 'best', b)
