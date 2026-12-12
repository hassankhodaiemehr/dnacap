"""Decode the DT4DDS test pool (design-free clusters) with our receiver and Trellis BMA.
usage: python decode.py SCENARIO [--grid 2,2.25,...] [--trials 40] [--workers 2] [--methods turbo,tbma]
Each trial: codeword f = t mod F, independent binomial read subsample (seed), both receivers on the same reads.
The receiver's channel model is the one fitted to the calibration pool (calib/air_<S>.json); no test-pool designs
are used except to score success (message bits)."""
import sys, os, json, gzip, time, argparse, numpy as np
from multiprocessing import Pool as MP
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, 'core'))

G = {}
def init(scen, tag, beta, tb):
    from dnastore import Pool
    m = json.load(open(os.path.join(HERE, 'runs', tag, 'meta.json')))
    pool = Pool(N=m['N'], S=m['S'], F=m['F'], rate=m['rate'], pilot_every=m['pilot_every'], L_I=m['L_I'], seed=m['pool_seed'])
    rng = np.random.default_rng(m.get('data_seed', ROLESEED[m['role']] + 77))
    data = rng.integers(0, 256, m['F'] * ((pool.K - 64) // 8), dtype=np.uint8).tobytes()
    msgs = pool.frame(data)
    cl = json.load(gzip.open(os.path.join(HERE, 'runs', tag, 'clusters.json.gz'), 'rt'))
    air = json.load(open(os.path.join(HERE, 'calib', f'air_{scen}.json')))
    mm = air['models']['geom_pos_full']
    model = dict(mode=mm['mode'], g=mm['g'], d=mm['d'], s=mm['s'], u=mm['u'], K=np.asarray(mm['K']).ravel().tolist())
    exs = []
    for f in range(m['F']):
        ex = pool.decoder(f, model, beta); ex.msg = msgs[f].astype(np.uint8)
        ex.reads = [cl.get(str(f * m['S'] + j), []) for j in range(m['S'])]
        ex.mean_avail = float(np.mean([len(r) for r in ex.reads])); ex.tbma_beta = tb
        exs.append(ex)
    G.update(pool=pool, exs=exs, m=m)

ROLESEED = {'cal': 3001, 'test': 5001}

def trial(task):
    cov, t, methods = task
    from dnastore import run_turbo
    from baselines import run_baseline
    exs = G['exs']; f = t % len(exs); ex = exs[f]; seed = 10000 + t; out = []
    for meth in methods:
        t0 = time.time()
        if meth == 'turbo':
            bits = run_turbo(ex, cov, seed, dedup=True); ok = bool((bits == ex.msg).all())
        elif meth.startswith('tbma'):
            dedup = meth.endswith('_dd'); algo = 'tbma_pil' if ex.pil.any() else 'tbma'
            if dedup:
                orig = ex.sample
                ex.sample = lambda c, s, _o=orig: (lambda r: ([list(dict.fromkeys(x)) for x in r[0]], r[1]))(_o(c, s))
                try: ok = bool(run_baseline(ex, cov, seed, algo))
                finally: ex.sample = orig
            else:
                ok = bool(run_baseline(ex, cov, seed, algo))
        out.append(dict(method=meth, cov=cov, trial=t, codeword=f, seed=seed, ok=ok, sec=round(time.time() - t0, 2)))
    return out

if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('scen'); ap.add_argument('--tag', default=None)
    ap.add_argument('--grid', default=None); ap.add_argument('--trials', type=int, default=40)
    ap.add_argument('--workers', type=int, default=2); ap.add_argument('--methods', default='turbo,tbma,tbma_dd')
    ap.add_argument('--beta', type=float, default=None); ap.add_argument('--out', default=None)
    a = ap.parse_args(); tag = a.tag or f'{a.scen}_test'
    if not os.path.exists(os.path.join(HERE, f'predictions_{a.scen}.json')):
        sys.exit('predictions file missing: freeze predictions before decoding the test pool')
    beta = a.beta if a.beta is not None else (0.6 if a.scen == 'C' else 1.0)
    tb = json.load(open(os.path.join(HERE, 'calib', f'tbma_{a.scen}.json'))) if os.path.exists(os.path.join(HERE, 'calib', f'tbma_{a.scen}.json')) else dict(be=0.25, bo=1.0)
    if a.grid in (None, 'auto'):     # around the frozen prediction: from c_UB - 0.25 to the P3 upper end + 1, 0.25 steps
        P = json.load(open(os.path.join(HERE, f'predictions_{a.scen}.json')))
        lo = max(0.5, (P['P2_c_UB'] or 1.0) - 0.25); hi = (P['P3_c10_interval'] or [lo, lo + 3])[1] + 1.0
        grid = [float(x) for x in np.round(np.arange(np.floor(lo * 4) / 4, hi + 1e-9, 0.25), 2)]
    else:
        grid = [float(x) for x in a.grid.split(',')]
    methods = a.methods.split(',')
    outf = a.out or os.path.join(HERE, 'results', f'trials_{tag}.jsonl'); os.makedirs(os.path.dirname(outf), exist_ok=True)
    done = set()
    if os.path.exists(outf):
        for l in open(outf):
            r = json.loads(l); done.add((r['method'], r['cov'], r['trial']))
    tasks = [(c, t, [mm for mm in methods if (mm, c, t) not in done]) for c in grid for t in range(a.trials)]
    tasks = [x for x in tasks if x[2]]
    print(f'{tag}: {len(tasks)} trials to run, beta {beta}, tbma {tb}', flush=True)
    with MP(a.workers, initializer=init, initargs=(a.scen, tag, beta, tb)) as mp, open(outf, 'a') as fo:
        for res in mp.imap_unordered(trial, tasks):
            for r in res: fo.write(json.dumps(r) + '\n')
            fo.flush()
