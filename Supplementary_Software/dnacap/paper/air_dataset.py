"""Per-dataset pipeline: fit channel models, model-based bounds, and data-driven achievable information rates (AIR).

usage: air_dataset.py name pairs_file [--ks 1,2,3,...] [--nfit 40000]
AIR_k: k reads of the same strand -> consensus x_hat -> auxiliary IDS model W'' fitted on held-out clusters ->
       AIR = E[log W''(x_hat|x) - log q''(x_hat)]/N  (bits/nt), an achievable rate for mismatched decoding with
       i.i.d. uniform codebooks (Arnold-Loeliger / GMI argument), estimated on real reads.
"""
import sys, json, time, argparse, collections, re
import numpy as np, edlib
from fitids import Data, fit, estep, air, summary
import theory_gen as TG

ap = argparse.ArgumentParser()
ap.add_argument('name'); ap.add_argument('pairs')
ap.add_argument('--ks', default='1,2,3,4,5,6,8,10,12,15,20')
ap.add_argument('--nfit', type=int, default=40000)
ap.add_argument('--iters', type=int, default=25)
ap.add_argument('--nclust', type=int, default=4000)
args = ap.parse_args()
t0 = time.time()
refs = [l.strip() for l in open(args.pairs + '.ref.fa') if not l.startswith('>')]
N = len(refs[0])
rows = []
for l in open(args.pairs):
    if l.startswith('#'): continue
    t = l.rstrip('\n').split('\t'); rows.append((int(t[0]), t[1], int(t[2]) if len(t) > 2 else 1))
full = [(r, s) for r, s, f in rows if f]
out = dict(name=args.name, N=N, reads=len(rows), full_reads=len(full), frac_full=len(full) / max(1, len(rows)))
rng = np.random.default_rng(1)
# split by reference (clusters) into fit / evaluation halves
refids = np.array(sorted(set(r for r, _ in full)))
rng.shuffle(refids); half = set(refids[: len(refids) // 2].tolist())
fitp = [p for p in full if p[0] in half]; evp = [p for p in full if p[0] not in half]
if len(fitp) > args.nfit: fitp = [fitp[i] for i in rng.choice(len(fitp), args.nfit, replace=False)]
dfit = Data(refs, fitp)
ev_sub = [evp[i] for i in rng.choice(len(evp), min(len(evp), args.nfit), replace=False)]
dev = Data(refs, ev_sub)
VAR = {'paper_const': (1, dict(positional=False, free_u=False, free_K=False, trailing=False)),
       'geom_pos_full': (0, dict(positional=True, trailing=True, smooth=2.0))}
out['models'] = {}
for vn, (mode, kw) in VAR.items():
    P, tot, _ = fit(dfit, mode=mode, iters=args.iters, **kw)
    _, llv, _ = estep(dev, P, mode, accumulate=False)
    a1, se1, _ = air(dev, P, mode)
    mm = dict(mode=mode, ll_val=float(np.mean(llv[np.isfinite(llv)])), air1=a1, air1_se=se1, **summary(P),
              g=P['g'].tolist(), d=P['d'].tolist(), s=P['s'].tolist())
    Pm, md = TG.model_from_fit(mm)
    G = TG.thmG(Pm, md); S = TG.sandwich(Pm, md, ks=[1, 2, 3, 4, 5, 6, 8, 10, 15, 20, 30])
    mm.update(thmG=G['lb'], Delta=S['Delta'], rho=S['rho'], HL=S['HL'], HA=S['HA'], sandwich=S['rows'])
    out['models'][vn] = mm
    print(args.name, vn, 'pi,pd,ps', round(mm['pi'], 5), round(mm['pd'], 5), round(mm['ps'], 5), 'll', round(mm['ll_val'], 3),
          'AIR1', round(a1, 4), '+-', round(se1, 4), 'thmG', round(G['lb'], 4), 'UB1', round(S['rows'][0]['ub'], 4),
          't', round(time.time() - t0), flush=True)

# ---------- consensus ----------
def consensus(reads, iters=3):
    k = len(reads)
    if k == 1: return reads[0]
    if k == 2:
        est = reads[0]
    else:
        idx = range(k) if k <= 12 else rng.choice(k, 12, replace=False)
        best = min(idx, key=lambda i: sum(edlib.align(reads[i], reads[j])['editDistance'] for j in idx if j != i))
        est = reads[best]
    for _ in range(iters):
        L = len(est)
        base = np.zeros((L, 4)); dele = np.zeros(L); ins = [collections.Counter() for _ in range(L + 1)]
        for r in reads:
            cg = edlib.align(r, est, task='path')['cigar']
            i = j = 0; pend = ''
            for n, op in re.findall(r'(\d+)([=XID])', cg):
                n = int(n)
                if op in '=X':
                    if pend: ins[j][pend] += 1; pend = ''
                    for t in range(n): base[j + t, 'ACGT'.index(r[i + t])] += 1
                    i += n; j += n
                elif op == 'D':
                    if pend: ins[j][pend] += 1; pend = ''
                    dele[j:j + n] += 1; j += n
                else:
                    pend += r[i:i + n]; i += n
            if pend: ins[j][pend] += 1
        new = []
        for j in range(L + 1):
            if ins[j]:
                s, c = ins[j].most_common(1)[0]
                if c > k / 2: new.append(s)
            if j < L and dele[j] <= base[j].sum():
                new.append('ACGT'[int(base[j].argmax())])
        nest = ''.join(new)
        if nest == est: break
        est = nest
    return est

by = collections.defaultdict(list)
for r, s in evp: by[r].append(s)
ks = [int(x) for x in args.ks.split(',')]
out['coverage_eval'] = dict(mean=float(np.mean([len(v) for v in by.values()])), clusters=len(by))
out['air_k'] = []
for k in ks:
    cl = [r for r, v in by.items() if len(v) >= k]
    if len(cl) < 400: break
    cl = [cl[i] for i in rng.choice(len(cl), min(len(cl), args.nclust), replace=False)]
    pairs = []
    for r in cl:
        v = by[r]; pick = [v[i] for i in rng.choice(len(v), k, replace=False)]
        xh = consensus(pick)
        if len(xh) > 0: pairs.append((r, xh))
    cut = len(pairs) // 2
    dA, dB = Data(refs, pairs[:cut]), Data(refs, pairs[cut:])
    res = dict(k=k, clusters=len(pairs))
    for vn, (mode, kw) in [('geom_pos_full', VAR['geom_pos_full'])]:
        P, _, _ = fit(dA, mode=mode, iters=args.iters, **kw)
        a, se, z = air(dB, P, mode)
        P2, _, _ = fit(dB, mode=mode, iters=args.iters, **kw)
        a2, se2, z2 = air(dA, P2, mode)
        res.update(air=(a + a2) / 2, air_se=float(np.sqrt(se ** 2 + se2 ** 2) / 2), **{'cons_' + k2: v for k2, v in summary(P).items() if k2 in ('pi', 'pd', 'ps')},
                   exact_frac=float(np.mean([refs[r] == x for r, x in pairs])))
    out['air_k'].append(res)
    print(args.name, 'k', k, 'AIR', round(res['air'], 4), '+-', round(res['air_se'], 4), 'cons rates', round(res['cons_pi'], 5), round(res['cons_pd'], 5),
          round(res['cons_ps'], 5), 'exact', round(res['exact_frac'], 3), 't', round(time.time() - t0), flush=True)
    json.dump(out, open(f'air_{args.name}.json', 'w'))
json.dump(out, open(f'air_{args.name}.json', 'w'))
print('DONE', args.name, round(time.time() - t0))
