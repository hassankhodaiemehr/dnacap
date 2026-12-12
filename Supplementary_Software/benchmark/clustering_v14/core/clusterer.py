"""Design-free clustering of a read pool (v14 clustering check).

MinHash locality-sensitive hashing of read k-mer sets proposes candidate pairs, which are joined by union-find when
their edit distance is below thr*N; singletons are then attached to the nearest multi-read cluster (k-mer voting
among cluster representatives, edit-distance verification). Same algorithm as the clustering check of v9-v12 (Methods,
"Clustering"); here it is applied inside every decoding trial, after the read subsample is drawn. Parameters
(k, threshold, bands) are tuned per dataset by tune.py on strand set 0 with a subsample seed not used in the benchmark.

The design labels are used only (i) to place each cluster at an outer-code position (each design receives the
largest cluster whose majority read comes from it, as in the paper) and (ii) to score purity and recall. Reads of a
cluster that come from other designs stay in it (contamination); reads outside the assigned cluster are lost.
"""
import collections, numpy as np, edlib
import scipy.sparse as sp

LUT = np.zeros(256, np.int64)
for _c, _v in zip(b'ACGT', range(4)): LUT[_c] = _v


def _kmers(s, k, pw):
    a = LUT[np.frombuffer(s.encode(), np.uint8)]
    if len(a) < k: return np.zeros(0, np.int64)
    return np.unique(np.lib.stride_tricks.sliding_window_view(a, k) @ pw)


def cluster_pool(reads, N, k=8, thrf=0.15, bands=8, rw=2, seed=0):
    """reads: list of str (shuffled pool). Returns root id per read."""
    R = len(reads)
    if R == 0: return np.zeros(0, int)
    rng = np.random.default_rng(seed)
    H = bands * rw; MASK = (1 << 61) - 1
    A = rng.integers(1, 2 ** 61 - 1, H, dtype=np.int64) | 1; B = rng.integers(0, 2 ** 61 - 1, H, dtype=np.int64)
    pw = 4 ** np.arange(k - 1, -1, -1)
    KM = [_kmers(s, k, pw) for s in reads]
    sig = np.full((R, H), MASK, np.int64)
    for i, km in enumerate(KM):
        if len(km): sig[i] = ((km[:, None] * A[None, :] + B[None, :]) & MASK).min(0)
    parent = np.arange(R)

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]; x = parent[x]
        return x
    thr = int(thrf * N)
    for b in range(bands):
        key = sig[:, b * rw] * 1000003 + sig[:, b * rw + 1]
        o = np.argsort(key, kind='stable'); ks = key[o]
        starts = np.flatnonzero(np.r_[True, ks[1:] != ks[:-1]]); ends = np.r_[starts[1:], R]
        for s_, e_ in zip(starts, ends):
            if e_ - s_ < 2: continue
            idx = o[s_:e_]; r0 = idx[0]
            for j in idx[1:]:
                if find(j) == find(r0): continue
                if edlib.align(reads[r0], reads[j], k=thr)['editDistance'] >= 0:
                    parent[find(j)] = find(r0)
    root = np.array([find(i) for i in range(R)])
    cl = collections.defaultdict(list)
    for i, r in enumerate(root): cl[r].append(i)
    reps = [r for r, v in cl.items() if len(v) >= 2]
    sing = [v[0] for v in cl.values() if len(v) == 1]
    if reps and sing:
        repidx = [cl[r][0] for r in reps]
        rows = [np.full(len(KM[i]), n_) for n_, i in enumerate(repidx)]; cols = [KM[i] for i in repidx]
        Mx = sp.csr_matrix((np.ones(sum(map(len, rows))), (np.concatenate(rows), np.concatenate(cols))),
                           shape=(len(reps), 4 ** k)).T.tocsr()
        thr2 = int(max(thrf, 0.35 if thrf >= 0.3 else thrf) * N)
        for i in sing:
            if not len(KM[i]): continue
            sc = np.asarray(Mx[KM[i]].sum(0)).ravel()
            for cand in np.argsort(sc)[-3:][::-1]:
                if edlib.align(reads[repidx[cand]], reads[i], k=thr2)['editDistance'] >= 0:
                    parent[i] = find(reps[cand]); break
        root = np.array([find(i) for i in range(R)])
    return root


def clustered_reads(reads_by_design, N, k, thrf, seed, bands=8):
    """Pool the reads of all designs, shuffle, cluster without labels, place clusters at code positions.
    Returns (per-design read lists, stats)."""
    rng = np.random.default_rng(seed + 7919)
    lab = np.array([j for j, rs in enumerate(reads_by_design) for _ in rs], int)
    pool = [r for rs in reads_by_design for r in rs]
    perm = rng.permutation(len(pool)); lab = lab[perm]; pool = [pool[i] for i in perm]
    root = cluster_pool(pool, N, k=k, thrf=thrf, bands=bands, seed=seed)
    cl = collections.defaultdict(list)
    for i, r in enumerate(root): cl[r].append(i)
    assign = {}; pur = 0
    for r, mem in cl.items():
        maj, m = collections.Counter(lab[mem].tolist()).most_common(1)[0]; pur += m
        if maj not in assign or len(mem) > len(cl[assign[maj]]): assign[maj] = r
    out = [[] for _ in reads_by_design]
    kept = 0; contam = 0
    for d, r in assign.items():
        out[d] = [pool[i] for i in cl[r]]
        own = int((lab[cl[r]] == d).sum()); kept += own; contam += len(cl[r]) - own
    R = max(len(pool), 1)
    stats = dict(purity=pur / R, recall=kept / R, contam=contam / max(kept + contam, 1), clusters=len(cl))
    return out, stats
