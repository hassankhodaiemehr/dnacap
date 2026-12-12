"""v14 clustering check: the v13 benchmark protocol with design-free clustering inside every trial.

After the read subsample is drawn, the reads of all 1,500 designs of the strand set are pooled, shuffled and
clustered without labels (core/clusterer.py); each design receives the largest cluster whose majority read is its own
(labels used only for this placement and for scoring). Each receiver then decodes these clusters with the same
read-collapsing setting that gave its reported result in v13/v13b. Everything else (strand sets, codes, 99%
Clopper-Pearson stopping rule, >= 60 trials to pass, caps) is unchanged from v13.

--- v13 docstring follows ---
File error rate versus coverage for the decoding benchmark, with adaptive stopping (v13).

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
CLUS = {   # dataset: (k-mer length, edit-distance threshold / N, LSH bands), from tune.py (tune.log)
    'song_0d': (6, 0.3, 16), 'organick': (8, 0.25, 24), 'meiser_unaged': (8, 0.25, 24),
    'cnr': (6, 0.2, 24), 'chandak0': (6, 0.4, 24), 'antk_f1': (6, 0.35, 24), 'lietard_capped': (6, 0.3, 24)}
NODEDUP = {('organick', 'tbma')}   # Trellis BMA on Organick was best without read collapsing (v13b)
TARGET, MAXFAIL, BATCH, MINN = 0.10, 30, 10, 20      # BATCH = 10 = 2 trials on each of the 5 strand sets
MINN_PASS = 60      # v13: a point is declared reliable (FER < 10%) only after >= 60 trials (0/60 -> 99% upper limit 0.085)
CAP = {'iterative': 150, 'dnaformer': 150}
NSETS = 5
DEFAULT_CAP = 150   # v14 robustness check (v13: 300)

PLAN = {   # dataset: [(receiver, coverage needed with ideal clusters in v13/v13b)]
    'song_0d':        [('turbo', 3.5), ('tbma', 3.75)],
    'organick':       [('turbo', 3), ('tbma', 3.5)],
    'meiser_unaged':  [('turbo', 3.5), ('tbma', 4.75)],
    'cnr':            [('turbo', 3.5), ('tbma_pil', 6)],
    'chandak0':       [('turbo', 2.75), ('tbma_pil', 3.25)],
    'antk_f1':        [('turbo', 3.5), ('tbma_pil', 4.5)],
    'lietard_capped': [('turbo', 2.75), ('tbma_pil', 3.25)],
}
DEDUP = os.environ.get('DNA_DEDUP', '1') == '1'     # set by --no-dedup in __main__ (inherited by workers)

EXTRA = {}; NAME_FOR_GRID = [None]
def grid(c0, avail):
    # clustering can only cost reads: quarter-read steps from just below the ideal-cluster threshold to 1 read above
    # (extended with --extend if a curve has not passed by then)
    g = [c0 - 0.25, c0, c0 + 0.25, c0 + 0.5, c0 + 0.75, c0 + 1.0] + EXTRA.get(NAME_FOR_GRID[0], [])
    return [float(c) for c in g if 1.0 <= c <= 0.95 * avail]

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
    dd = DEDUP and (name, method) not in NODEDUP
    key = (name, dset, method == 'turbo' or method.endswith('_pil'), dd)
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
    from clusterer import clustered_reads
    _sample = ex.sample; kk, thrf, nb = CLUS[name]
    def sample_clus(cov, seed, _s=_sample, _ex=ex):
        reads, rng = _s(cov, seed)
        reads, st = clustered_reads(reads, _ex.N, kk, thrf, seed, bands=nb)
        _ex.last_clus = st
        if dd: reads = [list(dict.fromkeys(rs)) for rs in reads]      # identical reads -> one copy, order kept
        return reads, rng
    ex.sample = sample_clus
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
    st = getattr(_EX.get((name, dset, method == 'turbo' or method.endswith('_pil'), DEDUP and (name, method) not in NODEDUP)), 'last_clus', {}) if _EX else {}
    return dict(name=name, method=method, cov=cov, seed=seed, set=dset, sec=round(time.time() - t, 1),
                dedup=DEDUP and (name, method) not in NODEDUP, clustered=True, **{k: round(v, 4) for k, v in st.items()}, **res)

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
            NAME_FOR_GRID[0] = (name, m); points += [(name, m, c) for c in grid(c0, avail)]
    active = [p for p in points if not finished(stats[p][1], stats[p][0], p[1])]
    print(f'{len(points)} coverage points, {len(active)} still active, {a.workers} CPU workers, budget {a.hours} h', flush=True)
    if a.dry: sys.exit()
    t_end = time.time() + 3600 * a.hours
    cpu = mp.Pool(a.workers, initializer=worker_init)
    gpu = cpu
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
    cpu.close()
    print('DONE' if time.time() < t_end else 'TIME BUDGET REACHED (run again to continue)', flush=True)
    f.close()
