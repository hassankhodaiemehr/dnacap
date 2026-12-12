"""Prospective DNA-storage encoder/decoder for validating the iterative soft receiver (v12 paper).

A file is split over F independent "files" (codewords) of S strands each, mirroring the five strand sets of the
benchmark.  Each strand = index (L_I nt, from a distance-3 codebook) + payload (N nt).
Payload: IRA code (rate R) -> random interleaver -> XOR with a message-INDEPENDENT pseudorandom scrambler (seeded)
-> 2 bits per base; optional pilot bases every `pilot_every` positions with pseudorandom known values.
Everything the decoder needs is in the JSON metadata (seeds and sizes); the decoder never sees the strands.
"""
import json, zlib, os, sys, itertools, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, 'core'))
from ira import IRA

B2 = 'ACGT'

def index_codebook(M, L, seed=7, dmin=3):
    """Greedy random codebook of M sequences of length L with pairwise Hamming distance >= dmin,
    GC 30-70% and no homopolymer longer than 3."""
    rng = np.random.default_rng(seed); book = np.zeros((0, L), np.int8); out = []
    def ok(v):
        s = ''.join(B2[c] for c in v); gc = sum(c in 'GC' for c in s) / L
        return 0.3 <= gc <= 0.7 and not any(c * 4 in s for c in B2)
    tries = 0
    while len(out) < M:
        tries += 1
        if tries > 200 * M: raise RuntimeError('codebook too small; increase L')
        v = rng.integers(0, 4, L).astype(np.int8)
        if not ok(v): continue
        if len(book) and ((book != v).sum(1) < dmin).any(): continue
        book = np.vstack([book, v]); out.append(''.join(B2[c] for c in v))
    return out, {w: k for k, w in enumerate(out)}

class Pool:
    def __init__(self, N=110, S=1500, F=5, rate=0.85, pilot_every=0, L_I=None, seed=2026):
        if L_I is None: L_I = 10 if pilot_every == 0 else 16      # longer, sparser index for error-prone reads
        self.N, self.S, self.F, self.rate, self.pe, self.L_I, self.seed = N, S, F, rate, pilot_every, L_I, seed
        self.pil = np.zeros(N, bool)
        if pilot_every: self.pil[pilot_every // 2::pilot_every] = True
        self.dpos = np.flatnonzero(~self.pil); self.Nd = len(self.dpos)
        self.n = 2 * self.Nd * S
        self.codes = [IRA(self.n, rate, q=3, seed=seed + f) for f in range(F)]
        self.K = self.codes[0].K
        rng = np.random.default_rng(seed + 1000)
        self.perm = [rng.permutation(self.n) for _ in range(F)]
        self.scr = [rng.integers(0, 2, (S, self.Nd, 2)).astype(np.uint8) for _ in range(F)]     # scrambler bits
        self.pilval = [rng.integers(0, 4, (S, int(self.pil.sum()))).astype(np.int8) for _ in range(F)]
        self.index, self.index_ball = index_codebook(F * S, L_I, seed=seed + 7, dmin=3 if L_I <= 10 else 6)
        self.index_arr = np.array([[B2.index(c) for c in w] for w in self.index], np.int8)

    def meta(self):
        return dict(N=self.N, S=self.S, F=self.F, rate=self.rate, pilot_every=self.pe, L_I=self.L_I, seed=self.seed,
                    K=self.K, bytes_per_codeword=(self.K - 64) // 8)

    # ---------- framing ----------
    def frame(self, data):
        """bytes -> F message bit-vectors of length K (32-bit length + 32-bit CRC header per codeword, then data)"""
        cap = (self.K - 64) // 8; msgs = []
        if len(data) > cap * self.F: raise ValueError(f'file too large: {len(data)} > {cap * self.F} bytes')
        rng = np.random.default_rng(self.seed + 5)
        for f in range(self.F):
            chunk = data[f * cap:(f + 1) * cap]
            hdr = len(chunk).to_bytes(4, 'big') + zlib.crc32(chunk).to_bytes(4, 'big')
            bits = np.unpackbits(np.frombuffer(hdr + chunk, np.uint8))
            pad = rng.integers(0, 2, self.K - len(bits)).astype(np.uint8)
            msgs.append(np.concatenate([bits, pad]))
        return msgs

    def deframe(self, bits):
        b = np.packbits(bits[:64]).tobytes(); L = int.from_bytes(b[:4], 'big'); crc = int.from_bytes(b[4:8], 'big')
        if L > (self.K - 64) // 8: return None, False
        data = np.packbits(bits[64:64 + 8 * L]).tobytes()
        return data, zlib.crc32(data) == crc

    # ---------- encoder ----------
    def encode(self, data):
        msgs = self.frame(data); strands = []
        for f in range(self.F):
            c = self.codes[f].encode(msgs[f]); cflat = np.empty(self.n, np.uint8); cflat[self.perm[f]] = c
            cb = cflat.reshape(self.S, self.Nd, 2) ^ self.scr[f]
            x = np.zeros((self.S, self.N), np.int8)
            x[:, self.dpos] = 2 * cb[..., 0] + cb[..., 1]; x[:, self.pil] = self.pilval[f]
            for j in range(self.S):
                strands.append(self.index[f * self.S + j] + ''.join(B2[v] for v in x[j]))
        return strands, msgs

    # ---------- clustering by index (design-free) ----------
    def cluster(self, reads, max_dist=None, margin=None):
        """reads -> dict strand_id -> list of payload reads (design-free).
        The read prefix is aligned to every index codeword (edit distance, codeword fully aligned, free end in the
        read); a read is assigned if the best distance is <= max_dist and beats the second best by >= margin.
        The payload starts where the best alignment ends."""
        L = self.L_I; max_dist = max_dist if max_dist is not None else (1 if L <= 10 else 4)
        margin = margin if margin is not None else (1 if L <= 10 else 2)
        W = self.index_arr; nW = len(W); out = {}
        lut = np.full(256, 4, np.int8)
        for c, v in zip(b'ACGT', range(4)): lut[c] = v
        for r in reads:
            if r[:L] in self.index_ball and max_dist <= 1:                       # fast path, exact match
                out.setdefault(self.index_ball[r[:L]], []).append(r[L:]); continue
            y = lut[np.frombuffer(r[:L + 3].encode(), np.uint8)]; m = len(y)
            prev = np.tile(np.arange(m + 1), (nW, 1))                             # D[0][j] = j (read prefix consumed)
            for i in range(1, L + 1):
                cur = np.empty_like(prev); cur[:, 0] = i
                sub = prev[:, :-1] + (W[:, i - 1:i] != y[None, :])
                cur[:, 1:] = np.minimum(sub, prev[:, 1:] + 1)
                for j in range(1, m + 1): cur[:, j] = np.minimum(cur[:, j], cur[:, j - 1] + 1)
                prev = cur
            lo, hi = max(0, L - 3), min(m, L + 3)
            dj = prev[:, lo:hi + 1]; best = dj.min(1); k = int(best.argmin()); b = best[k]
            second = np.partition(best, 1)[1] if nW > 1 else 99
            if b <= max_dist and second - b >= margin:
                j = lo + int(dj[k].argmin()); out.setdefault(k, []).append(r[j:])
        return out

    # ---------- decoder ----------
    def decoder(self, f, model, beta=1.0):
        """Experiment-like object for codeword f, usable with core.decode_demo.Experiment.run(.., 'turbo')."""
        from decode_demo import Experiment, Model
        ex = Experiment.__new__(Experiment)
        ex.name, ex.N, ex.S = 'prospective', self.N, self.S
        ex.model = Model(model); ex.passes, ex.beta, ex.eps = 4, beta, 0.01
        ex.pil, ex.dpos, ex.code, ex.perm = self.pil, self.dpos, self.codes[f], self.perm[f]
        ex.density = 2 * self.rate * self.Nd / self.N
        ex.sbits = self.scr[f]
        ex.pprior = np.full((self.S, self.N, 4), 0.25)
        if self.pil.any():
            pp = np.full((self.S, int(self.pil.sum()), 4), 1e-6)
            np.put_along_axis(pp, self.pilval[f][..., None].astype(np.int64), 1 - 3e-6, -1); ex.pprior[:, self.pil] = pp
        ex.msg = np.zeros(self.K, np.uint8)
        return ex

def decode_file(pool, clusters, model, beta=1.0, cov=None, seed=0, dedup=True):
    """clusters: dict strand_id -> payload reads. Returns (bytes, all_crc_ok, per-codeword status)."""
    import decode_demo
    out = b''; status = []
    for f in range(pool.F):
        ex = pool.decoder(f, model, beta)
        reads = [clusters.get(f * pool.S + j, []) for j in range(pool.S)]
        ex.reads = reads; ex.mean_avail = max(1e-9, float(np.mean([len(r) for r in reads])))
        bits = run_turbo(ex, cov if cov else ex.mean_avail, seed, dedup)
        data, ok = pool.deframe(bits); status.append(ok); out += data if data else b''
    return out, all(status), status

def run_turbo(ex, cov, seed, dedup=True):
    """Same receiver as the v13 benchmark ('turbo' in decode_demo.Experiment.run, identical reads collapsed after
    subsampling), returning the message bits."""
    from decode_demo import detect, base_to_bitllr, bitllr_to_base, enc
    reads, rng = ex.sample(cov, seed); N, S = ex.N, ex.S
    if dedup: reads = [list(dict.fromkeys(rs)) for rs in reads]
    ys = [enc(r) for rs in reads for r in rs if r and set(r) <= set('ACGT')]
    sid = [j for j, rs in enumerate(reads) for r in rs if r and set(r) <= set('ACGT')]
    prior = ex.pprior.copy(); hard = None
    for t in range(3):
        like, _ = detect(ex.model, N, ys, sid, prior.reshape(-1))
        logL = np.zeros((S, N, 4)); np.add.at(logL, np.asarray(sid, int), ex.beta * np.log(np.maximum(like, 1e-300)))
        Pb = np.exp(logL - logL.max(-1, keepdims=True)); Pb /= Pb.sum(-1, keepdims=True)
        ch = ex.to_code_llr(base_to_bitllr(Pb))
        hard, post, ext, it = ex.code.decode(ch, return_ext=True)
        if ex.code.syndrome_ok(hard): break
        cp = bitllr_to_base(ex.from_code_llr(ext)) * ex.pprior; prior = cp / cp.sum(-1, keepdims=True)
    return hard[:ex.code.K]

# ---------- read simulator (for power analysis only) ----------
def simulate_reads(strands, model, L_I, mean_cov, cv=0.4, dropout=0.005, seed=0):
    """Reads from the fitted positional channel (index positions use the mean payload rates), with gamma-distributed
    strand abundance (coefficient of variation cv) and structural dropouts."""
    rng = np.random.default_rng(seed)
    g = np.asarray(model['g']); d = np.asarray(model['d']); s = np.asarray(model['s']); u = np.asarray(model['u'])
    Km = np.asarray(model['K']).reshape(4, 4); Km = Km / np.maximum(Km.sum(1, keepdims=True), 1e-300)
    G = np.r_[np.full(L_I, g.mean()), g]; Dd = np.r_[np.full(L_I, d.mean()), d]; Ss = np.r_[np.full(L_I, s.mean()), s]
    shape = 1 / cv ** 2; ab = rng.gamma(shape, 1 / shape, len(strands)) * (rng.random(len(strands)) > dropout)
    counts = rng.poisson(mean_cov * ab); reads = []
    for x, k in zip(strands, counts):
        xv = [B2.index(c) for c in x]
        for _ in range(k):
            out = []
            for i in range(len(xv) + 1):
                n_ins = rng.geometric(1 - G[i]) - 1 if model['mode'] == 0 else int(rng.random() < G[i])
                out += [B2[rng.choice(4, p=u)] for _ in range(n_ins)]
                if i == len(xv): break
                r = rng.random()
                if r < Dd[i]: continue
                a = xv[i]
                out.append(B2[a] if r < 1 - Ss[i] else B2[rng.choice(4, p=Km[a])])
            reads.append(''.join(out))
    rng.shuffle(reads)
    return reads
