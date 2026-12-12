"""Design-free clustering of reads (MinHash LSH + edit-distance verification + union-find), evaluated against
the design labels, which are used only for scoring.
usage: cluster_reads.py name pairs_file [kmer] [bands]
writes clus_<name>.json: per-design read lists of the cluster assigned to it, and clustering statistics
"""
import sys, json, collections, numpy as np, edlib, time
name, pf = sys.argv[1], sys.argv[2]
KM = int(sys.argv[3]) if len(sys.argv) > 3 else 8
BANDS = int(sys.argv[4]) if len(sys.argv) > 4 else 8; RW = 2
refs = [l.strip() for l in open(pf + '.ref.fa') if not l.startswith('>')]; N = len(refs[0])
lab, reads = [], []
for l in open(pf):
    if l.startswith('#'): continue
    t = l.rstrip('\n').split('\t')
    if 0.75 * N <= len(t[1]) <= 1.35 * N: lab.append(int(t[0])); reads.append(t[1])
lab = np.array(lab); R = len(reads); t0 = time.time()
LUT = np.full(256, 0, np.int64)
for c, v in zip(b'ACGT', range(4)): LUT[c] = v
rng = np.random.default_rng(0)
H = BANDS * RW
A = rng.integers(1, 2 ** 61 - 1, H, dtype=np.int64) | 1; B = rng.integers(0, 2 ** 61 - 1, H, dtype=np.int64)
sig = np.empty((R, H), np.int64)
pw = 4 ** np.arange(KM - 1, -1, -1)
for i, s in enumerate(reads):
    a = LUT[np.frombuffer(s.encode(), np.uint8)]
    km = np.unique(np.lib.stride_tricks.sliding_window_view(a, KM) @ pw)
    hv = (km[:, None] * A[None, :] + B[None, :]) & ((1 << 61) - 1)
    sig[i] = hv.min(0)
print('signatures', round(time.time() - t0), flush=True)
parent = np.arange(R)
def find(x):
    while parent[x] != x:
        parent[x] = parent[parent[x]]; x = parent[x]
    return x
THRF = float(sys.argv[5]) if len(sys.argv) > 5 else 0.3
thr = int(THRF * N); calls = 0
for b in range(BANDS):
    key = sig[:, b * RW] * 1000003 + sig[:, b * RW + 1]
    o = np.argsort(key, kind='stable'); ks = key[o]
    starts = np.flatnonzero(np.r_[True, ks[1:] != ks[:-1]])
    ends = np.r_[starts[1:], R]
    for s_, e_ in zip(starts, ends):
        if e_ - s_ < 2: continue
        idx = o[s_:e_]; r0 = idx[0]
        for j in idx[1:]:
            if find(j) == find(r0): continue
            calls += 1
            if edlib.align(reads[r0], reads[j], k=thr)['editDistance'] >= 0:
                parent[find(j)] = find(r0)
    print('band', b, 'calls', calls, round(time.time() - t0), flush=True)
root = np.array([find(i) for i in range(R)])
cl = collections.defaultdict(list)
for i, r in enumerate(root): cl[r].append(i)
# second pass: attach singletons to multi-read clusters by k-mer voting against cluster representatives
import scipy.sparse as sp
reps = [r for r, v in cl.items() if len(v) >= 2]; repidx = [cl[r][0] for r in reps]
def kms(s):
    a = LUT[np.frombuffer(s.encode(), np.uint8)]
    return np.unique(np.lib.stride_tricks.sliding_window_view(a, KM) @ pw)
rows = []; cols = []
for n_, i in enumerate(repidx):
    k = kms(reads[i]); rows.append(np.full(len(k), n_)); cols.append(k)
Mx = sp.csr_matrix((np.ones(sum(map(len, rows))), (np.concatenate(rows), np.concatenate(cols))), shape=(len(reps), 4 ** KM)).T.tocsr()
sing = [v[0] for v in cl.values() if len(v) == 1]; attached = 0
for i in sing:
    sc = np.asarray(Mx[kms(reads[i])].sum(0)).ravel()
    for cand in np.argsort(sc)[-3:][::-1]:
        if edlib.align(reads[repidx[cand]], reads[i], k=int(max(THRF, 0.35 if THRF >= 0.3 else THRF) * N))['editDistance'] >= 0:
            parent[i] = find(reps[cand]); attached += 1; break
root = np.array([find(i) for i in range(R)])
cl = collections.defaultdict(list)
for i, r in enumerate(root): cl[r].append(i)
print('attached singletons', attached, 'of', len(sing), round(time.time() - t0), flush=True)
# evaluation with labels
sizes = np.array([len(v) for v in cl.values()])
purity_num = 0; assign = {}
for r, members in cl.items():
    cnt = collections.Counter(lab[members]); maj, m = cnt.most_common(1)[0]
    purity_num += m
    if maj not in assign or len(members) > len(cl[assign[maj]]): assign[maj] = r
nd = len(set(lab.tolist()))
recall = np.mean([collections.Counter(lab[cl[assign[d]]])[d] / (lab == d).sum() for d in assign])
contam = np.mean([1 - collections.Counter(lab[cl[assign[d]]])[d] / len(cl[assign[d]]) for d in assign])
stats = dict(reads=R, clusters=len(cl), designs_with_reads=nd, designs_assigned=len(assign), purity=purity_num / R,
             recall_main=float(recall), contamination_main=float(contam), singletons=int((sizes == 1).sum()), edlib_calls=calls,
             seconds=round(time.time() - t0))
print(stats, flush=True)
out = {int(d): [reads[i] for i in cl[r]] for d, r in assign.items()}
json.dump(dict(stats=stats, clusters=out), open(f'clus_{name}.json', 'w'))
