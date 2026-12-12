"""Benchmark: published read-reconstruction methods + the same outer IRA code, on the same reads and the same
coverage grid as our iterative receiver.

Baselines (hard decisions):
  iterative : Iterative reconstruction (Sabary et al., Sci. Rep. 2024; authors' C++ code)
  bmala     : BMA-lookahead (Gopalan et al.; used by Organick et al. 2018; implementation of Sabary et al.)
  abpoa     : partial-order-alignment consensus (abPOA)
Baseline (soft decisions):
  tbma      : Trellis BMA (Srinivasavaradhan et al., ISIT 2021), our implementation on the same fitted channel model;
              tbma_pil uses the known pilot bases as input prior
Baseline (soft decisions, DNAformer datasets only):
  dnaformer : DNAformer (Bar-Lev et al. 2025), published checkpoint; its per-base probabilities feed the decoder

Baselines are run without pilots (pilots help only a detector that uses them), with the code rate chosen so that the
net density equals that of our receiver. Hard estimates of the correct length are given, per base, the posterior of the true base given the estimated
base from the 4x4 confusion matrix measured in that trial (an oracle calibration at the symbol level, converted
exactly to bit LLRs); estimates of the wrong
length are erased. (v12: the reliability is the 4x4 confusion law of estimate versus true base measured in that
trial, which is converted to bit LLRs by marginalisation; v11 used a single symbol error rate.)
"""
import sys, json, time, numpy as np
from decode_demo import Experiment, base_to_bitllr, enc
from recon_ext import reconstruct

CFG = {  # name: (rate, pilot_every, nsub, lenfilter, beta) of our receiver, from run_dec*.sh
    'meiser_unaged': (0.85, 0, 0, (0.75, 1.35), 1.0), 'organick': (0.85, 0, 6000, (0.75, 1.35), 1.0),
    'song_0d': (0.9, 0, 8000, (0.75, 1.35), 1.0), 'dnaf_illu': (0.9, 0, 0, (0.75, 1.35), 1.0),
    'dnaf_nano': (0.8, 10, 0, (0.75, 1.35), 1.0), 'cnr': (0.8, 10, 0, (0.75, 1.35), 1.0),
    'chandak0': (0.6, 5, 0, (0.8, 1.25), 0.6), 'antk_f1': (0.7, 5, 0, (0.9, 1.15), 0.6),
    'lietard_capped': (0.7, 5, 0, (0.9, 1.15), 0.6)}
GRID = [1, 1.5, 2, 2.5, 3, 3.5, 4, 4.5, 5, 6, 7, 8, 10, 12, 15, 20, 25, 30, 40, 50]

def oracle_post(E, X):
    """oracle calibration: P(true base = a | estimated base = e) from the confusion matrix of this trial (add-0.5)"""
    C = np.full((4, 4), 0.5); np.add.at(C, (X.ravel(), E.ravel()), 1)
    Pt = C / C.sum(0, keepdims=True)          # column e: law of the true base given estimate e
    return Pt.T[E]                            # (..., 4)

def calibrated(E, X):
    """oracle calibration of hard estimates: 4x4 confusion law P(true = a | estimate = b) measured in this trial
    (add-1/2 smoothing); returns per-symbol probability rows (...,4) for the estimates E"""
    C = np.full((4, 4), 0.5); np.add.at(C, (E.ravel(), X.ravel()), 1)
    C /= C.sum(1, keepdims=True); C = np.clip(C, 1e-3, 1); C /= C.sum(1, keepdims=True)
    return C[E]

def run_baseline(ex, cov, seed, algo):
    if algo == 'turbo_np':                      # our iterative receiver, without pilots, same density
        return bool(ex.run(cov, seed, 'turbo')['ok'])
    if algo == 'canchor_np':                    # same, with the consensus as alignment anchor instead of pilots
        return bool(ex.run(cov, seed, 'canchor')['ok'])
    reads, rng = ex.sample(cov, seed)
    N, S = ex.N, ex.S
    Pb = np.full((S, N, 4), 0.25)
    js = [j for j, rs in enumerate(reads) if rs]
    if algo in ('tbma', 'tbma_pil'):          # Trellis BMA (soft posteriors, separate detection and decoding)
        from tbma_wrap import tbma
        Pb = tbma(ex.model, N, reads, ex.pprior, **getattr(ex, 'tbma_beta', {}))
        Pb = np.clip(Pb, 1e-6, 1); Pb /= Pb.sum(-1, keepdims=True)
    elif algo in ('dnaformer', 'dnaformer_hard'):
        import os
        cdir = os.environ.get('DF_CACHE', 'df_cache'); os.makedirs(cdir, exist_ok=True)
        cf = f'{cdir}/{ex.name}_{cov}_{seed}.npy'
        if os.path.exists(cf): Pd = np.load(cf)
        else:
            import dnaformer_wrap as DF
            Pd = DF.probs([reads[j] for j in js], rng); np.save(cf, Pd)
        if algo == 'dnaformer':
            eps = 1e-3
            Pb[js, 12:] = (1 - eps) * Pd + eps / 4
        else:   # argmax with reliability calibrated on the true symbol error rate (as for the hard baselines)
            E = Pd.argmax(-1); Pb[js, 12:] = oracle_post(E, ex.x[js][:, 12:])
        # index bases (first 12 nt, used for binning): per-position majority of the reads
        for t, j in enumerate(js):
            cnt = np.zeros((12, 4))
            for r in reads[j]:
                v = enc(r[:12]); ok = v >= 0; cnt[np.arange(len(v))[ok], v[ok]] += 1
            Pb[j, :12] = (cnt + 0.5) / (cnt + 0.5).sum(-1, keepdims=True)
    elif algo.endswith('_pil') and algo != 'tbma_pil':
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
            Pb[J, I] = oracle_post(E, ex.x[J, I])
    else:
        est = reconstruct([reads[j] for j in js], N, algo)
        good = [(j, e) for j, e in zip(js, est) if len(e) == N and set(e) <= set('ACGT')]
        if good:
            E = np.stack([enc(e) for _, e in good]); jj = np.array([j for j, _ in good])
            Pb[jj] = oracle_post(E, ex.x[jj])
    ch = ex.to_code_llr(base_to_bitllr(Pb))
    hard, post, it = ex.code.decode(ch)
    ok = bool((hard[:ex.code.K] == ex.msg).all())
    return ok

