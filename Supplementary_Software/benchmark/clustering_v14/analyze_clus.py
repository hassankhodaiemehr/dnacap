"""Summarize the v14 clustering check: threshold coverage per dataset/receiver (same rule as Table 3), the
ideal-cluster threshold from v13/v13b, and clustering quality."""
import json, collections, sys, numpy as np
from scipy.stats import beta
def cp(k, n, a=0.01):
    return (0.0 if k == 0 else beta.ppf(a/2, k, n-k+1)), (1.0 if k == n else beta.ppf(1-a/2, k+1, n-k))
IDEAL = {('song_0d','turbo'):3.5,('song_0d','tbma'):3.75,('organick','turbo'):3,('organick','tbma'):3.5,
         ('meiser_unaged','turbo'):3.5,('meiser_unaged','tbma'):4.75,('cnr','turbo'):3.5,('cnr','tbma_pil'):6,
         ('chandak0','turbo'):2.75,('chandak0','tbma_pil'):3.25,('antk_f1','turbo'):3.5,('antk_f1','tbma_pil'):4.5,
         ('lietard_capped','turbo'):2.75,('lietard_capped','tbma_pil'):3.25}
P = collections.defaultdict(lambda: [0, 0]); Q = collections.defaultdict(list); err = 0
for l in open(sys.argv[1] if len(sys.argv) > 1 else 'results/trials.jsonl'):
    r = json.loads(l)
    if r.get('ok') is None: err += 1; continue
    p = (r['name'], r['method'], r['cov']); P[p][0] += 1; P[p][1] += (not r['ok'])
    Q[r['name']].append((r['purity'], r['recall'], r['contam']))
out = {}
for (n, m), c0 in IDEAL.items():
    pts = sorted((c, *P[(n, m, c)]) for (a, b, c) in P if (a, b) == (n, m))
    thr = None
    for i, (c, N_, k) in enumerate(pts):
        if N_ >= 60 and cp(k, N_)[1] < 0.10 and all(kk / NN < 0.10 for (_, NN, kk) in pts[i+1:] if NN):
            thr = c; break
    out[f'{n}|{m}'] = dict(ideal=c0, clustered=thr, points=[dict(cov=c, n=N_, fails=k) for c, N_, k in pts])
for n, v in Q.items():
    a = np.array(v); out[n + '|clustering'] = dict(purity=float(a[:,0].mean()), recall=float(a[:,1].mean()),
                                                    contam=float(a[:,2].mean()), recall_min=float(a[:,1].min()))
out['_errors'] = err
json.dump(out, open('results/summary_clus.json', 'w'), indent=1)
for k, v in out.items():
    if '|clustering' in k: print(k, {a: round(b, 4) for a, b in v.items()})
    elif k != '_errors': print(k, 'ideal', v['ideal'], 'clustered', v['clustered'], ' '.join(f"{p['cov']:g}:{p['fails']}/{p['n']}" for p in v['points']))
print('errors', err)
