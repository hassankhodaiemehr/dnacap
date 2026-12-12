"""Clustering pool-size stress test (reassessment extra item 6): cluster the reads of one strand set (1,500 designs)
and of the union of the five sets (up to 7,500 designs; Chandak has 1,466 designs in total) with the same tuned
parameters, at the ideal-cluster threshold coverage, and compare purity and recall."""
import sys, json, gzip, numpy as np
sys.path.insert(0, 'core'); import clusterer as C
CL = {'song_0d': (6, 0.3, 16, 3.5), 'organick': (8, 0.25, 24, 3), 'meiser_unaged': (8, 0.25, 24, 3.5), 'cnr': (6, 0.2, 24, 3.5),
      'chandak0': (6, 0.4, 24, 2.75), 'antk_f1': (6, 0.35, 24, 3.5), 'lietard_capped': (6, 0.3, 24, 2.75)}
out = {}
for n, (k, th, b, c) in CL.items():
    sets = [json.load(gzip.open(f'data/{n}_s{s}.json.gz', 'rt')) for s in range(5)]
    N = sets[0]['N']; rng = np.random.default_rng(11)
    def sub(d): p = min(1, c / d['mean_avail']); return [[r for r in rs if rng.random() < p] for rs in d['reads']]
    one = sub(sets[0])
    if n == 'chandak0':
        allr = one; nd = len(one)
    else:
        seen = {}; allr = []
        for d in sets:
            for x, rs in zip(d['x'], sub(d)):
                key = bytes(np.asarray(x, np.int8))
                if key in seen: continue
                seen[key] = 1; allr.append(rs)
        nd = len(allr)
    res = {}
    for lab, R in (('1 set', one), ('5 sets', allr)):
        st = []
        for seed in (1, 2):
            _, s_ = C.clustered_reads(R, N, k, th, seed, bands=b); st.append(s_)
        res[lab] = {q: float(np.mean([s[q] for s in st])) for q in ('purity', 'recall', 'contam')}
    res['designs'] = nd; out[n] = res
    print(n, nd, {l: {q: round(v, 4) for q, v in r.items()} for l, r in res.items() if l != 'designs'}, flush=True)
json.dump(out, open('scale_test.json', 'w'), indent=1)
