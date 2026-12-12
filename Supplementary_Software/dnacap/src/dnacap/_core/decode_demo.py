"""Decode a file from real DNA-storage reads with an IRA code spread over many strands (coset construction).

The designed strands x_j of a public dataset are fixed.  A random message m is encoded into an IRA codeword c,
whose bits are mapped to (strand, position, bit); the coset offset s = x XOR c is known to the decoder, so each
stored strand is a codeword of the coset code C + s and the real reads of x_j are reads of that codeword.
Receivers:
  'cons_hard' : consensus of the reads; if its length is N, bits with fixed reliability, otherwise erased
  'cons_soft' : consensus treated as a single read by the IDS detector (soft output)
  'soft'      : every read detected separately (IDS forward-backward), likelihoods multiplied per position
  'turbo'     : 'soft' plus iterations between detector (code extrinsic as prior) and decoder
"""
import ctypes, json, collections, time, sys, os
import numpy as np
from ira import IRA
HERE = os.path.dirname(os.path.abspath(__file__))
_L = ctypes.CDLL(os.path.join(HERE, 'libdetect.so'))
_d = ctypes.POINTER(ctypes.c_double); _i = ctypes.POINTER(ctypes.c_int); _b = ctypes.POINTER(ctypes.c_byte)
D = lambda a: np.ascontiguousarray(a, np.float64).ctypes.data_as(_d)
ENC = np.full(256, -1, np.int8)
for c, v in zip(b'ACGT', range(4)): ENC[c] = v
def enc(s): return ENC[np.frombuffer(s.encode(), np.uint8)]

class Model:
    def __init__(self, mm):
        self.mode = mm['mode']; self.g = np.asarray(mm['g']); self.d = np.asarray(mm['d']); self.s = np.asarray(mm['s'])
        self.u = np.asarray(mm['u']); self.K = np.asarray(mm['K']).ravel()

def detect(model, N, reads, strand_ids, prior):
    """reads: list of int8 arrays; returns per-read likelihoods (R,N,4) and log-likelihoods"""
    R = len(reads)
    if R == 0: return np.zeros((0, N, 4)), np.zeros(0)
    lens = np.array([len(y) for y in reads], np.int32); off = np.concatenate([[0], np.cumsum(lens)[:-1]]).astype(np.int32)
    yc = np.ascontiguousarray(np.concatenate(reads), np.int8); sid = np.asarray(strand_ids, np.int32)
    out = np.empty(R * N * 4); ll = np.empty(R)
    _L.detect_batch(N, model.mode, R, off.ctypes.data_as(_i), lens.ctypes.data_as(_i), yc.ctypes.data_as(_b), sid.ctypes.data_as(_i),
                    D(model.g), D(model.d), D(model.s), D(model.u), D(model.K), D(prior), out.ctypes.data_as(_d), ll.ctypes.data_as(_d))
    return out.reshape(R, N, 4), ll

def base_to_bitllr(Pb):
    """Pb (...,4) base probabilities of x with base value v = 2 b1 + b0 -> LLRs (log P(bit=0)/P(bit=1)) for (b1, b0)."""
    eps = 1e-300
    l1 = np.log(Pb[..., 0] + Pb[..., 1] + eps) - np.log(Pb[..., 2] + Pb[..., 3] + eps)
    l0 = np.log(Pb[..., 0] + Pb[..., 2] + eps) - np.log(Pb[..., 1] + Pb[..., 3] + eps)
    return np.stack([l1, l0], -1)

def bitllr_to_base(L):
    """bit LLRs (...,2) for (b1,b0) of x -> base probabilities (...,4) assuming independent bits"""
    p1 = 1 / (1 + np.exp(np.clip(L[..., 0], -50, 50))); p0 = 1 / (1 + np.exp(np.clip(L[..., 1], -50, 50)))   # P(bit=1)
    P = np.stack([(1 - p1) * (1 - p0), (1 - p1) * p0, p1 * (1 - p0), p1 * p0], -1)
    return P / P.sum(-1, keepdims=True)

def consensus(reads, rng, iters=3):
    import edlib, re
    k = len(reads)
    if k == 1: return reads[0]
    idx = list(range(k)) if k <= 12 else list(rng.choice(k, 12, replace=False))
    est = reads[min(idx, key=lambda i: sum(edlib.align(reads[i], reads[j])['editDistance'] for j in idx if j != i))] if k > 2 else reads[0]
    for _ in range(iters):
        L = len(est); base = np.zeros((L, 4)); dele = np.zeros(L); ins = [collections.Counter() for _ in range(L + 1)]
        for r in reads:
            cg = edlib.align(r, est, task='path')['cigar']; i = j = 0; pend = ''
            for n, op in re.findall(r'(\d+)([=XID])', cg):
                n = int(n)
                if op in '=X':
                    if pend: ins[j][pend] += 1; pend = ''
                    for t in range(n): base[j + t, 'ACGT'.index(r[i + t])] += 1
                    i += n; j += n
                elif op == 'D':
                    if pend: ins[j][pend] += 1; pend = ''
                    dele[j:j + n] += 1; j += n
                else: pend += r[i:i + n]; i += n
            if pend: ins[j][pend] += 1
        new = []
        for j in range(L + 1):
            if ins[j]:
                s, c = ins[j].most_common(1)[0]
                if c > k / 2: new.append(s)
            if j < L and dele[j] <= base[j].sum(): new.append('ACGT'[int(base[j].argmax())])
        nest = ''.join(new)
        if nest == est: break
        est = nest
    return est

class Experiment:
    def __init__(self, name, pairs, model_json, S=1500, seed=0, lenfilter=(0.75, 1.35), clusters=None, nsub=0):
        refs = [l.strip() for l in open(pairs + '.ref.fa') if not l.startswith('>')]
        self.N = N = len(refs[0])
        byg = collections.defaultdict(list)
        for l in open(pairs):
            if l.startswith('#'): continue
            t = l.rstrip('\n').split('\t'); byg[int(t[0])].append(t[1])
        by = byg if clusters is None else clusters
        rng = np.random.default_rng(seed)
        pool = np.arange(len(refs)) if not nsub else np.random.default_rng(0).choice(len(refs), nsub, replace=False)
        self.sel = rng.choice(pool, min(S, len(pool)), replace=False)
        self.S = len(self.sel)
        self.x = np.stack([enc(refs[j]) for j in self.sel])                    # S x N
        lo, hi = lenfilter
        self.reads = [[r for r in by.get(int(j), []) if lo * N <= len(r) <= hi * N] for j in self.sel]
        allcnt = [len([r for r in v if lo * N <= len(r) <= hi * N]) for v in byg.values()]   # sequencing effort (all reads)
        self.mean_avail = float(np.sum(allcnt) / len(pool))
        self.model = Model(json.load(open(model_json))['models']['geom_pos_full'])
        self.name = name
        self.passes, self.beta, self.eps = 4, 1.0, 0.01

    def setup_code(self, rate, seed=0, q=3, q_hi=None, frac_hi=0.0, pilot_every=0):
        """pilot_every > 0: every pilot_every-th base of each strand is a known pilot (excluded from the code)."""
        N = self.N
        self.pil = np.zeros(N, bool)
        if pilot_every: self.pil[pilot_every // 2::pilot_every] = True
        self.dpos = np.flatnonzero(~self.pil); Nd = len(self.dpos)
        n = 2 * Nd * self.S
        self.code = IRA(n, rate, q=q, seed=seed, q_hi=q_hi, frac_hi=frac_hi)
        self.density = 2 * rate * Nd / N
        rng = np.random.default_rng(seed + 100)
        self.perm = rng.permutation(n)
        self.msg = rng.integers(0, 2, self.code.K).astype(np.uint8)
        c = self.code.encode(self.msg)
        cflat = np.empty(n, np.uint8); cflat[self.perm] = c
        cb = cflat.reshape(self.S, Nd, 2)
        xb = np.stack([(self.x >> 1) & 1, self.x & 1], -1).astype(np.uint8)[:, self.dpos]
        self.sbits = xb ^ cb
        # base prior from pilots
        self.pprior = np.full((self.S, N, 4), 0.25)
        if self.pil.any():
            pp = np.full((self.S, int(self.pil.sum()), 4), 1e-6); idx = self.x[:, self.pil]
            np.put_along_axis(pp, idx[..., None], 1 - 3e-6, -1); self.pprior[:, self.pil] = pp

    def sample(self, cov, seed):
        rng = np.random.default_rng(seed)
        p = min(1.0, cov / self.mean_avail)
        return [[r for r in rs if rng.random() < p] for rs in self.reads], rng

    def to_code_llr(self, xbit_llr):
        """xbit_llr: (S,N,2) LLRs of x bits at all positions -> code-bit LLRs (data positions only)"""
        L = np.where(self.sbits == 1, -xbit_llr[:, self.dpos], xbit_llr[:, self.dpos])
        return L.reshape(-1)[self.perm]

    def from_code_llr(self, cl):
        """code-bit extrinsic LLRs -> (S,N,2) LLRs of x bits (zero at pilot positions)"""
        flat = np.empty(self.code.n); flat[self.perm] = cl
        L = flat.reshape(self.S, len(self.dpos), 2)
        out = np.zeros((self.S, self.N, 2)); out[:, self.dpos] = np.where(self.sbits == 1, -L, L)
        return out

    def run(self, cov, seed, method, turbo_iters=3, ehard=0.02):
        reads, rng = self.sample(cov, seed)
        N, S = self.N, self.S
        cover = np.array([len(r) for r in reads])
        uni = np.full((S, N, 4), 0.25)
        if method in ('iter', 'iterturbo'):
            ys = [enc(r) for rs in reads for r in rs]; sid = np.asarray([j for j, rs in enumerate(reads) for _ in rs], int)
            R_ = len(ys); code_ext = np.zeros((S, N, 4))           # log-domain prior from the code
            loglike = np.zeros((R_, N, 4))
            outer = turbo_iters if method == 'iterturbo' else 1
            for t in range(outer):
                for p in range(self.passes):
                    tot = np.zeros((S, N, 4)); np.add.at(tot, sid, loglike)
                    pri = self.beta * (tot[sid] - loglike) + code_ext[sid]          # leave-one-out prior per read
                    pri = np.exp(pri - pri.max(-1, keepdims=True)); pri /= pri.sum(-1, keepdims=True)
                    pri = (1 - self.eps) * pri + self.eps * 0.25
                    like, _ = detect(self.model, N, ys, np.arange(R_), pri.reshape(-1)) if R_ else (np.zeros((0, N, 4)), None)
                    loglike = np.log(np.maximum((1 - self.eps) * like + self.eps * 0.25, 1e-300))
                tot = np.zeros((S, N, 4)); np.add.at(tot, sid, self.beta * loglike)
                Pb = np.exp(tot - tot.max(-1, keepdims=True)); Pb /= Pb.sum(-1, keepdims=True)
                ch = self.to_code_llr(base_to_bitllr(Pb))
                hard, post, ext, it = self.code.decode(ch, return_ext=True)
                if self.code.syndrome_ok(hard): break
                code_ext = np.log(np.maximum(bitllr_to_base(self.from_code_llr(ext)), 1e-300))
        elif method in ('soft', 'turbo', 'canchor'):
            ys = [enc(r) for rs in reads for r in rs]; sid = [j for j, rs in enumerate(reads) for _ in rs]
            prior = self.pprior.copy()
            base_prior = self.pprior
            if method == 'canchor':
                # pilot-free anchoring: the alignment prior of each strand is its consensus sequence (if of length N),
                # held with confidence self.anchor; the code's extrinsic information is combined with it in later passes
                base_prior = self.pprior.copy(); a = getattr(self, 'anchor', 0.7)
                for j, rs in enumerate(reads):
                    if len(rs) < 2: continue
                    cs = consensus(rs, rng)
                    if len(cs) != N: continue
                    v = enc(cs); pj = np.full((N, 4), (1 - a) / 3); pj[np.arange(N), v] = a
                    base_prior[j] = pj * base_prior[j]; base_prior[j] /= base_prior[j].sum(-1, keepdims=True)
                prior = base_prior.copy()
            for t in range(turbo_iters if method in ('turbo', 'canchor') else 1):
                like, _ = detect(self.model, N, ys, sid, prior.reshape(-1))
                logL = np.zeros((S, N, 4))
                np.add.at(logL, np.asarray(sid, int), self.beta * np.log(np.maximum(like, 1e-300)))
                Pb = np.exp(logL - logL.max(-1, keepdims=True)); Pb /= Pb.sum(-1, keepdims=True)
                ch = self.to_code_llr(base_to_bitllr(Pb))
                hard, post, ext, it = self.code.decode(ch, return_ext=True)
                if self.code.syndrome_ok(hard): break
                cp = bitllr_to_base(self.from_code_llr(ext)) * base_prior
                prior = cp / cp.sum(-1, keepdims=True)
        else:
            Pb = np.full((S, N, 4), 0.25); ys, sid = [], []
            for j, rs in enumerate(reads):
                if not rs: continue
                cs = consensus(rs, rng)
                if method == 'cons_hard':
                    if len(cs) == N:
                        v = enc(cs); Pb[j] = ehard / 3; Pb[j, np.arange(N), v] = 1 - ehard
                else:
                    ys.append(enc(cs)); sid.append(j)
            if method == 'cons_soft' and ys:
                like, _ = detect(self.model, N, ys, sid, self.pprior.reshape(-1))
                Pb[np.asarray(sid)] = like
            ch = self.to_code_llr(base_to_bitllr(Pb))
            hard, post, it = self.code.decode(ch)
        ok = bool((hard[:self.code.K] == self.msg).all())
        return dict(ok=ok, info_err=int((hard[:self.code.K] != self.msg).sum()), mean_cov=float(cover.mean()),
                    dropout=float((cover == 0).mean()))

def min_coverage(ex, method, covs, seeds=(1, 2, 3), need=3, **kw):
    """smallest coverage on the grid at which >= need of the seeds decode (scanning upward)"""
    res = {}
    for c in covs:
        r = [ex.run(c, s, method, **kw) for s in seeds]
        res[c] = r
        if sum(x['ok'] for x in r) >= need: return c, res
    return None, res

if __name__ == '__main__':
    name, pairs, mj = sys.argv[1], sys.argv[2], sys.argv[3]
    rate = float(sys.argv[4]); S = int(sys.argv[5]) if len(sys.argv) > 5 else 1500
    ex = Experiment(name, pairs, mj, S=S); ex.setup_code(rate)
    print(name, 'N', ex.N, 'S', ex.S, 'mean available reads', round(ex.mean_avail, 2), 'rate', rate, 'density', 2 * rate, flush=True)
    for meth in sys.argv[6].split(',') if len(sys.argv) > 6 else ['turbo', 'soft', 'cons_soft', 'cons_hard']:
        for c in [1, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10, 12, 15, 20]:
            if c > ex.mean_avail: break
            t = time.time(); r = ex.run(c, 1, meth)
            print(meth, c, r, round(time.time() - t, 1), flush=True)
            if r['ok']: break

def detect_pairs(model, N, pairs, prior):
    """pairs: list of (y1, y2) int8 arrays; prior (R,N,4). returns (R,N,4) joint likelihoods"""
    R = len(pairs)
    if R == 0: return np.zeros((0, N, 4)), np.zeros(0)
    assert model.mode == 0
    ys = [p[0] for p in pairs] + [p[1] for p in pairs]
    lens = np.array([len(y) for y in ys], np.int32); off = np.concatenate([[0], np.cumsum(lens)[:-1]]).astype(np.int32)
    yc = np.ascontiguousarray(np.concatenate(ys), np.int8)
    out = np.empty(R * N * 4); ll = np.empty(R)
    o1, l1, o2, l2 = off[:R].copy(), lens[:R].copy(), off[R:].copy(), lens[R:].copy()
    _L.detect_pair_batch(N, R, o1.ctypes.data_as(_i), l1.ctypes.data_as(_i), o2.ctypes.data_as(_i), l2.ctypes.data_as(_i), yc.ctypes.data_as(_b),
                         D(model.g), D(model.d), D(model.s), D(model.u), D(model.K), D(np.ascontiguousarray(prior).reshape(-1)), out.ctypes.data_as(_d), ll.ctypes.data_as(_d))
    return out.reshape(R, N, 4), ll
