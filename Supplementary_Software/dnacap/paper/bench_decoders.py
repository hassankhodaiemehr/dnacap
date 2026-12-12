"""Benchmark: published read-reconstruction methods + the same outer IRA code, on the same reads and the same
coverage grid as our iterative receiver.

Baselines (hard decisions):
  iterative : Iterative reconstruction (Sabary et al., Sci. Rep. 2024; authors' C++ code)
  bmala     : BMA-lookahead (Gopalan et al.; used by Organick et al. 2018; implementation of Sabary et al.)
  abpoa     : partial-order-alignment consensus (abPOA)
Baseline (soft decisions, DNAformer datasets only):
  dnaformer : DNAformer (Bar-Lev et al. 2025), published checkpoint; its per-base probabilities feed the decoder

Baselines are run without pilots (pilots help only a detector that uses them), with the code rate chosen so that the
net density equals that of our receiver. Hard estimates of the correct length are given a reliability equal to their
measured symbol error rate in that trial (an oracle calibration that favours the baselines); estimates of the wrong
length are erased.
"""
import sys, json, time, numpy as np
from decode_demo import Experiment, base_to_bitllr, enc
from recon_ext import reconstruct

P = './data/proc/'
CFG = {  # name: (rate, pilot_every, nsub, lenfilter, beta) of our receiver, from run_dec*.sh
    'meiser_unaged': (0.85, 0, 0, (0.75, 1.35), 1.0), 'organick': (0.85, 0, 6000, (0.75, 1.35), 1.0),
    'song_0d': (0.9, 0, 8000, (0.75, 1.35), 1.0), 'dnaf_illu': (0.9, 0, 0, (0.75, 1.35), 1.0),
    'dnaf_nano': (0.8, 10, 0, (0.75, 1.35), 1.0), 'cnr': (0.8, 10, 0, (0.75, 1.35), 1.0),
    'chandak0': (0.6, 5, 0, (0.8, 1.25), 0.6), 'antk_f1': (0.7, 5, 0, (0.9, 1.15), 0.6),
    'lietard_capped': (0.7, 5, 0, (0.9, 1.15), 0.6)}
GRID = [1, 1.5, 2, 2.5, 3, 3.5, 4, 4.5, 5, 6, 7, 8, 10, 12, 15, 20, 25, 30, 40, 50]

def run_baseline(ex, cov, seed, algo):
    if algo == 'turbo_np':                      # our iterative receiver, without pilots, same density
        return bool(ex.run(cov, seed, 'turbo')['ok'])
    if algo == 'canchor_np':                    # same, with the consensus as alignment anchor instead of pilots
        return bool(ex.run(cov, seed, 'canchor')['ok'])
    reads, rng = ex.sample(cov, seed)
    N, S = ex.N, ex.S
    Pb = np.full((S, N, 4), 0.25)
    js = [j for j, rs in enumerate(reads) if rs]
    if algo in ('dnaformer', 'dnaformer_hard'):
        import os
        os.makedirs('df_cache', exist_ok=True)
        cf = f'df_cache/{ex.name}_{cov}_{seed}.npy'
        if os.path.exists(cf): Pd = np.load(cf)
        else:
            import dnaformer_wrap as DF
            Pd = DF.probs([reads[j] for j in js], rng); np.save(cf, Pd)
        if algo == 'dnaformer':
            eps = 1e-3
            Pb[js, 12:] = (1 - eps) * Pd + eps / 4
        else:   # argmax with reliability calibrated on the true symbol error rate (as for the hard baselines)
            E = Pd.argmax(-1); err = float((E != ex.x[js][:, 12:]).mean()); eh = min(max(err, 1e-3), 0.5)
            sub = np.full(Pd.shape, eh / 3); np.put_along_axis(sub, E[..., None], 1 - eh, -1); Pb[js, 12:] = sub
        # index bases (first 12 nt, used for binning): per-position majority of the reads
        for t, j in enumerate(js):
            cnt = np.zeros((12, 4))
            for r in reads[j]:
                v = enc(r[:12]); ok = v >= 0; cnt[np.arange(len(v))[ok], v[ok]] += 1
            Pb[j, :12] = (cnt + 0.5) / (cnt + 0.5).sum(-1, keepdims=True)
    elif algo.endswith('_pil'):
        # pilot-anchored hard reconstruction: the reconstruction is aligned to the pilot skeleton (pilots known,
        # other positions wildcards); segments between consecutive pilots that contain an indel are erased, the
        # other bases are kept with oracle-calibrated reliability
        import edlib
        est = reconstruct([reads[j] for j in js], N, algo[:-4])
        pil = np.flatnonzero(ex.pil); bounds = np.r_[-1, pil, N]
        keepE, keepJ, keepI = [], [], []
        for j, e in zip(js, est):
            if not e or not set(e) <= set('ACGT'): continue
            tmpl = ''.join('ACGT'[ex.x[j, i]] if ex.pil[i] else 'N' for i in range(N))
            al = edlib.align(tmpl, e, mode='NW', task='path',
                             additionalEqualities=[('N', b) for b in 'ACGT'])
            if al['cigar'] is None: continue
            import re
            mapped = np.full(N, -1); bad = np.zeros(N + 1, bool); ti = qi = 0
            for n, op in re.findall(r'(\d+)([=XID])', al['cigar']):
                n = int(n)
                if op in '=X':
                    for t in range(n): mapped[ti + t] = qi + t
                    ti += n; qi += n
                elif op == 'I':                 # edlib: template (query) positions absent from e (deletion)
                    bad[ti:ti + n] = True; ti += n
                else:                           # 'D': extra bases in e (insertion) before template position ti
                    bad[min(ti, N - 1)] = True; bad[max(ti - 1, 0)] = True; qi += n
            seg = np.searchsorted(pil, np.arange(N))           # segment index of every position
            segbad = np.zeros(len(pil) + 1, bool)
            for i in np.flatnonzero(bad[:N]): segbad[seg[i]] = True
            ok = (mapped >= 0) & ~segbad[seg] & ~ex.pil
            idx = np.flatnonzero(ok)
            keepJ += [j] * len(idx); keepI += idx.tolist(); keepE += [ 'ACGT'.index(e[mapped[i]]) for i in idx ]
        if keepJ:
            J = np.array(keepJ); I = np.array(keepI); E = np.array(keepE)
            err = float((E != ex.x[J, I]).mean()); eh = min(max(err, 1e-3), 0.5)
            Pb[J, I] = eh / 3; Pb[J, I, E] = 1 - eh
    else:
        est = reconstruct([reads[j] for j in js], N, algo)
        good = [(j, e) for j, e in zip(js, est) if len(e) == N and set(e) <= set('ACGT')]
        if good:
            E = np.stack([enc(e) for _, e in good]); jj = np.array([j for j, _ in good])
            err = float((E != ex.x[jj]).mean()); eh = min(max(err, 1e-3), 0.5)
            Pb[jj] = eh / 3; Pb[jj[:, None], np.arange(N)[None], E] = 1 - eh
    ch = ex.to_code_llr(base_to_bitllr(Pb))
    hard, post, it = ex.code.decode(ch)
    ok = bool((hard[:ex.code.K] == ex.msg).all())
    return ok

if __name__ == '__main__':
    name, algos = sys.argv[1], sys.argv[2].split(',')
    rate, pil, nsub, lf, beta = CFG[name]
    pf = P + (name + '.pp' if name != 'cnr' else 'cnr.pairs')
    ex = Experiment(name, pf, f'air_{name}.json', S=1500, nsub=nsub, lenfilter=lf); ex.beta = beta
    ex.setup_code(rate, pilot_every=pil); dens = ex.density
    if not any(a.endswith('_pil') for a in algos):
        ex.setup_code(dens / 2, pilot_every=0)                   # same net density, no pilots
    assert abs(ex.density - dens) < 1e-9
    ours = json.load(open(f'dec_{name}_{rate}_p{pil}.json'))['methods']['turbo']['cmin']
    out = dict(name=name, density=dens, rate_baseline=dens / 2, turbo=ours, mean_avail=ex.mean_avail, methods={})
    try: out = json.load(open(f'bench_{name}.json')) | dict(density=dens, turbo=ours)
    except Exception: pass
    print(name, 'density', round(dens, 3), 'turbo cmin', ours, 'avail', round(ex.mean_avail, 1), flush=True)
    for algo in algos:
        start = max(0, GRID.index(ours) - 2) if ours in GRID else 0
        G = [c for c in GRID[start:] if c <= 0.95 * ex.mean_avail and c <= 30]
        if len(sys.argv) > 3: G = [float(x) if '.' in x else int(x) for x in sys.argv[3].split(',')]
        prev = out['methods'].get(algo, {}).get('trials', {}) if len(sys.argv) > 3 else {}
        res = {}; cmin = None
        def ok_at(c):
            oks = []
            for sd in (1, 2, 3):
                t = time.time(); oks.append(run_baseline(ex, c, sd, algo))
                print(algo, c, sd, oks[-1], round(time.time() - t, 1), 's', flush=True)
                if sum(oks) >= 2 or (len(oks) - sum(oks)) >= 2: break
            res[c] = oks; return sum(oks) >= 2
        lo, hi = 0, len(G) - 1                       # bisection on the grid (decoding is monotone in coverage)
        while lo <= hi:
            mid = (lo + hi) // 2
            if ok_at(G[mid]): cmin = G[mid]; hi = mid - 1
            else: lo = mid + 1
        trials = dict(prev); trials.update({str(k): v for k, v in res.items()})
        succ = [float(k) for k, v in trials.items() if sum(v) >= 2]
        cmin = min(succ) if succ else None
        if cmin is not None and cmin == int(cmin): cmin = int(cmin)
        out['methods'][algo] = dict(cmin=cmin, trials=trials, max_tested=max(float(k) for k in trials) if trials else None)
        json.dump(out, open(f'bench_{name}.json', 'w'), indent=1)
        print('RESULT', name, algo, cmin, flush=True)
