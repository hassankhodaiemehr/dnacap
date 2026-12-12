"""File error rate versus coverage for the decoding benchmark, with adaptive stopping (v13).

v13 = v12 + read deduplication: after a read subsample is drawn, identical reads within a cluster are collapsed to one
copy before ANY receiver sees them (ours, Trellis BMA, abPOA, Iterative reconstruction, DNAformer). This is design-free
receiver preprocessing; coverage c still counts sequenced reads (deduplication happens after subsampling).
Use --no-dedup to reproduce v12.

Each trial draws one of NSETS = 5 independently frozen design sets (1,500 designs each, own code, interleaver and
message; set = seed mod 5) and an independent read subsample, so the error rate averages over designs, codes and
read sampling.

For every dataset, receiver and coverage on a grid around the previously found threshold, independent read
subsamples are decoded in batches of 10 until one of these holds:
  * 30 failures (file not recovered) have been observed            -> error rate known to about +-35% (95%)
  * the 99% Clopper-Pearson interval of the file error rate lies entirely above or entirely below the 10% target
    (and at least 20 trials were run)                               -> the point is clearly failing or clearly reliable
  * the trial cap is reached (200; 100 for Iterative reconstruction and DNAformer, which are slow)
analyze.py turns the counts into file-error-rate curves with exact binomial intervals and the coverage needed for a
file error rate below 10%.

usage:  python run_stats.py [--workers N] [--hours H] [--only name1,name2] [--methods m1,m2] [--dry]
Results are appended to results/trials.jsonl; the run is resumable and stops cleanly after --hours.
"""
import os, sys, json, gzip, time, argparse, multiprocessing as mp, collections
import numpy as np
from scipy.stats import beta as Beta
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, 'core'))
OUT = os.path.join(HERE, 'results', 'trials.jsonl')
TARGET, MAXFAIL, BATCH, MINN = 0.10, 30, 10, 20      # BATCH = 10 = 2 trials on each of the 5 strand sets
MINN_PASS = 60      # v13: a point is declared reliable (FER < 10%) only after >= 60 trials (0/60 -> 99% upper limit 0.085)
CAP = {'iterative': 150, 'dnaformer': 150}
NSETS = 5
DEFAULT_CAP = 300   # v13: 300 (v12: 200) so that points near the threshold get intervals of about +-4%

PLAN = {   # dataset: [(receiver, threshold found in v12, reads per strand)]
    'song_0d':        [('turbo', 3.5), ('tbma', 4), ('abpoa', 4), ('iterative', 4)],
    'dnaf_illu':      [('turbo', 3), ('tbma', 3), ('abpoa', 3.5), ('iterative', 3.5), ('dnaformer', 4.5)],
    'organick':       [('turbo', 3), ('tbma', 3.5), ('abpoa', 4)],
    'meiser_unaged':  [('turbo', 3.5), ('tbma', 5), ('abpoa', 5)],
    'dnaf_nano':      [('turbo', 2.5), ('tbma_pil', 3), ('abpoa_pil', 4.5), ('dnaformer', 4.5)],
    'cnr':            [('turbo', 3.5), ('tbma_pil', 6), ('abpoa_pil', 10)],
    'chandak0':       [('turbo', 3), ('tbma_pil', 3.5), ('abpoa_pil', 8)],
    'antk_f1':        [('turbo', 3.5), ('tbma_pil', 4.5), ('abpoa_pil', 9), ('iterative', 11)],
    'lietard_capped': [('turbo', 3), ('tbma_pil', 3)],
}
DEDUP = os.environ.get('DNA_DEDUP', '1') == '1'     # set by --no-dedup in __main__ (inherited by workers)

def grid(c0, avail):
    if c0 <= 6:      # v13: half-read steps, plus quarter-read steps just below and at the v12 threshold
        g = np.unique(np.r_[np.arange(max(1.0, c0 - 1.0), c0 + 2.01, 0.5), [c0 - 0.75, c0 - 0.25, c0 + 0.25]])
        g = g[g >= 1.0]
    else: g = np.unique(np.round(np.arange(0.6, 1.41, 0.1) * c0, 1))
    return [float(c) for c in g if c <= 0.95 * avail]

def cp(k, n, a=0.01):   # v13: 99% exact Clopper-Pearson intervals
    lo = 0.0 if k == 0 else Beta.ppf(a / 2, k, n - k + 1)
    hi = 1.0 if k == n else Beta.ppf(1 - a / 2, k + 1, n - k)
    return lo, hi

def finished(fails, n, method):
    if fails >= MAXFAIL or n >= CAP.get(method, DEFAULT_CAP): return True
    lo, hi = cp(fails, n) if n else (0.0, 1.0)
    if n >= MINN and lo > TARGET: return True          # clearly failing: 20 trials are enough
    if n >= MINN_PASS and hi < TARGET: return True     # clearly reliable: needs >= 60 trials
    return False

_EX = collections.OrderedDict()
def load(name, method, dset):
    key = (name, dset, method == 'turbo' or method.endswith('_pil'))
    if key in _EX: _EX.move_to_end(key); return _EX[key]
    from decode_demo import Experiment, Model
    d = json.load(gzip.open(os.path.join(HERE, 'data', f'{name}_s{dset}.json.gz'), 'rt'))
    ex = Experiment.__new__(Experiment)
    ex.name, ex.N, ex.S = name, d['N'], d['S']
    ex.x = np.asarray(d['x'], np.int8); ex.reads = d['reads']; ex.mean_avail = d['mean_avail']
    ex.model = Model(d['model']); ex.passes, ex.beta, ex.eps = 4, d['beta'], 0.01
    ex.tbma_beta = d.get('tbma_beta', {})
    ex.setup_code(d['rate'], pilot_every=d['pilot_every'], seed=d['code_seed'])
    if not key[2]:
        dens = ex.density; ex.setup_code(dens / 2, pilot_every=0, seed=d['code_seed'])
    if DEDUP:
        _sample = ex.sample
        def sample_dedup(cov, seed, _s=_sample):
            reads, rng = _s(cov, seed)
            return [list(dict.fromkeys(rs)) for rs in reads], rng      # identical reads -> one copy, order kept
        ex.sample = sample_dedup
    _EX[key] = ex
    while len(_EX) > 4: _EX.popitem(last=False)
    return ex

def run_one(task):
    name, method, cov, seed = task
    t = time.time(); dset = seed % NSETS
    try:
        ex = load(name, method, dset)
        if method == 'turbo':
            r = ex.run(cov, seed, 'turbo'); res = {'ok': bool(r['ok']), 'info_err': int(r['info_err'])}
        elif method == 'dnaformer':
            from baselines import run_baseline
            s, h = bool(run_baseline(ex, cov, seed, 'dnaformer')), bool(run_baseline(ex, cov, seed, 'dnaformer_hard'))
            res = {'ok': s or h, 'soft': s, 'hard': h}
            cf = os.path.join(os.environ.get('DF_CACHE', 'df_cache'), f'{name}_{cov}_{seed}.npy')
            if os.path.exists(cf): os.remove(cf)
        else:
            from baselines import run_baseline
            res = {'ok': bool(run_baseline(ex, cov, seed, method))}
    except Exception as e:
        res = {'ok': None, 'error': repr(e)}
    return dict(name=name, method=method, cov=cov, seed=seed, set=dset, sec=round(time.time() - t, 1), dedup=DEDUP, **res)

def worker_init():
    os.environ['OMP_NUM_THREADS'] = '1'

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--workers', type=int, default=max(1, int(0.8 * os.cpu_count())))
    ap.add_argument('--hours', type=float, default=19.0)
    ap.add_argument('--only', default=''); ap.add_argument('--methods', default=''); ap.add_argument('--dry', action='store_true')
    ap.add_argument('--no-dedup', action='store_true', help='reproduce v12 (no read deduplication)')
    a = ap.parse_args()
    if a.no_dedup:
        os.environ['DNA_DEDUP'] = '0'; DEDUP = False
    print('read deduplication:', 'ON' if DEDUP else 'OFF', flush=True)
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    stats = collections.defaultdict(lambda: [0, 0, 0])          # point -> [n, fails, next_seed]
    if os.path.exists(OUT):
        for l in open(OUT):
            r = json.loads(l)
            if r.get('ok') is None: continue
            p = (r['name'], r['method'], r['cov']); s = stats[p]
            s[0] += 1; s[1] += (not r['ok']); s[2] = max(s[2], r['seed'] - 100)
    points = []
    for name, ms in PLAN.items():
        if a.only and name not in a.only.split(','): continue
        avail = json.load(gzip.open(os.path.join(HERE, 'data', name + '_s0.json.gz'), 'rt'))['mean_avail']
        for m, c0 in ms:
            if a.methods and m not in a.methods.split(','): continue
            points += [(name, m, c) for c in grid(c0, avail)]
    active = [p for p in points if not finished(stats[p][1], stats[p][0], p[1])]
    print(f'{len(points)} coverage points, {len(active)} still active, {a.workers} CPU workers, budget {a.hours} h', flush=True)
    if a.dry: sys.exit()
    t_end = time.time() + 3600 * a.hours
    cpu = mp.Pool(a.workers, initializer=worker_init)
    gpu = mp.get_context('spawn').Pool(1)
    f = open(OUT, 'a'); inflight = {}; ndone = 0; t0 = time.time()

    def submit(p):
        s = stats[p]; pool = gpu if p[1] == 'dnaformer' else cpu
        hs = []
        for _ in range(BATCH):
            s[2] += 1
            hs.append(pool.apply_async(run_one, ((p[0], p[1], p[2], 100 + s[2]),)))
        inflight[p] = hs

    # slow methods first so that they are spread over the whole run
    for p in sorted(active, key=lambda p: -(p[2] * (6 if p[1] in CAP else 1))): submit(p)
    while inflight:
        time.sleep(2)
        for p in list(inflight):
            hs = inflight[p]
            if not all(h.ready() for h in hs): continue
            del inflight[p]
            for h in hs:
                r = h.get(); f.write(json.dumps(r) + '\n'); ndone += 1
                if r.get('ok') is None: print('ERROR', r, flush=True); continue
                stats[p][0] += 1; stats[p][1] += (not r['ok'])
            f.flush()
            n, k = stats[p][0], stats[p][1]
            if n == 0:
                print(f'{(time.time() - t0) / 3600:5.2f} h  {p[0]:15s} {p[1]:10s} c={p[2]:<5g} n=  0 (all errors)  '
                      f'active={len(inflight)}', flush=True)
            else:
                lo, hi = cp(k, n)
                print(f'{(time.time() - t0) / 3600:5.2f} h  {p[0]:15s} {p[1]:10s} c={p[2]:<5g} n={n:3d} fail={k:3d} '
                      f'FER={k / n:.3f} [{lo:.3f},{hi:.3f}]  active={len(inflight)}', flush=True)
            if not finished(k, n, p[1]) and time.time() < t_end: submit(p)
    cpu.close(); gpu.close()
    print('DONE' if time.time() < t_end else 'TIME BUDGET REACHED (run again to continue)', flush=True)
    f.close()
