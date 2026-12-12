"""v15 confirmation run (answers reassessment R1, R2, R12).

Prespecified, fixed-sample design on held-out file realizations:
  * points: for each dataset, our receiver at its reported coverage c_ours, the best published method (Trellis BMA) at
    c_ours (paired comparison) and at its own reported coverage c_other (all from Table 3 of v12b, frozen before this run);
  * N_FIXED = 200 trials per point, no interim looks;
  * every trial is a fresh file: a new outer code, interleaver and message (code seed never used before) on one of the
    five design sets (set = trial mod 5), and a fresh read subsample;
  * paired: at a given coverage, both receivers decode the same read subsample of the same file (same seed);
  * decision: exact binomial test of FER < 10% (one-sided, fixed n); reported per point at alpha = 0.01 and with
    Bonferroni over all pass claims.
Read collapsing: our receiver always; Trellis BMA at its better setting from v13/v13b.
"""
import os, sys, json, time, multiprocessing as mp
import run_stats as RS
N_FIXED = 200; SEED0 = 500000
POINTS = [  # (dataset, method, coverage, role)
 ('song_0d','turbo',3.5,'ours'), ('song_0d','tbma',3.5,'paired'), ('song_0d','tbma',3.75,'other'),
 ('dnaf_illu','turbo',3.0,'ours'), ('dnaf_illu','tbma',3.0,'other'),
 ('organick','turbo',3.0,'ours'), ('organick','tbma',3.0,'paired'), ('organick','tbma',3.5,'other'),
 ('meiser_unaged','turbo',3.5,'ours'), ('meiser_unaged','tbma',3.5,'paired'), ('meiser_unaged','tbma',4.75,'other'),
 ('dnaf_nano','turbo',2.5,'ours'), ('dnaf_nano','tbma_pil',2.5,'paired'), ('dnaf_nano','tbma_pil',3.0,'other'),
 ('cnr','turbo',3.5,'ours'), ('cnr','tbma_pil',3.5,'paired'), ('cnr','tbma_pil',6.0,'other'),
 ('chandak0','turbo',2.75,'ours'), ('chandak0','tbma_pil',2.75,'paired'), ('chandak0','tbma_pil',3.25,'other'),
 ('antk_f1','turbo',3.5,'ours'), ('antk_f1','tbma_pil',3.5,'paired'), ('antk_f1','tbma_pil',4.5,'other'),
 ('lietard_capped','turbo',2.75,'ours'), ('lietard_capped','tbma_pil',2.75,'paired'), ('lietard_capped','tbma_pil',3.25,'other')]
NODEDUP = {('organick', 'tbma')}
OUT = 'results/trials.jsonl'

_orig_load = RS.load
def load(name, method, dset):
    RS.DEDUP = (name, method) not in NODEDUP
    ex = _orig_load(name, method, dset)
    return ex

def run_one(task):
    name, method, cov, seed = task
    t = time.time(); dset = seed % 5
    try:
        ex = load(name, method, dset)
        pil = method == 'turbo' or method.endswith('_pil')
        d = RS.json.load(RS.gzip.open(os.path.join(RS.HERE, 'data', f'{name}_s{dset}.json.gz'), 'rt')) if not hasattr(ex, '_cfg') else None
        if d is not None:
            ex._cfg = (d['rate'], d['pilot_every']) if pil else (ex.density / 2, 0)
        rate, pe = ex._cfg
        ex.setup_code(rate, pilot_every=pe, seed=SEED0 + 7 * seed)        # fresh code, interleaver, message
        if method == 'turbo':
            r = ex.run(cov, seed, 'turbo'); res = {'ok': bool(r['ok'])}
        else:
            from baselines import run_baseline
            res = {'ok': bool(run_baseline(ex, cov, seed, method))}
    except Exception as e:
        res = {'ok': None, 'error': repr(e)}
    return dict(name=name, method=method, cov=cov, seed=seed, set=dset, code_seed=SEED0 + 7 * seed,
                dedup=(name, method) not in NODEDUP, sec=round(time.time() - t, 1), **res)

if __name__ == '__main__':
    os.makedirs('results', exist_ok=True)
    done = set()
    if os.path.exists(OUT):
        for l in open(OUT):
            r = json.loads(l)
            if r.get('ok') is not None: done.add((r['name'], r['method'], r['cov'], r['seed']))
    tasks = [(n, m, c, SEED0 + s) for (n, m, c, _) in POINTS for s in range(N_FIXED) if (n, m, c, SEED0 + s) not in done]
    tasks.sort(key=lambda t: (t[3], t[0]))   # interleave points so partial results are balanced
    print(len(tasks), 'trials to run', flush=True)
    with mp.Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 2, initializer=RS.worker_init) as p, open(OUT, 'a') as f:
        for i, r in enumerate(p.imap_unordered(run_one, tasks, chunksize=4)):
            f.write(json.dumps(r) + '\n'); f.flush()
            if i % 100 == 0: print(i, r, flush=True)
    print('DONE', flush=True)
