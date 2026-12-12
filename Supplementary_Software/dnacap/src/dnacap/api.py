"""Public API of dnacap. All rates are in bits per nucleotide."""
import json, collections
import numpy as np

import fitids as _F
import theory_gen as _TG
import pool as _P

BASES = 'ACGT'

# ----------------------------------------------------------------------------------------------- data
def _read_fasta(path):
    seqs, cur = [], []
    for l in open(path):
        l = l.strip()
        if not l: continue
        if l.startswith('>'):
            if cur: seqs.append(''.join(cur)); cur = []
        else: cur.append(l.upper())
    if cur: seqs.append(''.join(cur))
    return seqs

class Reads:
    """Designs (equal length N) and reads grouped by design."""
    def __init__(self, designs, by_design):
        self.designs = list(designs); self.N = len(self.designs[0])
        assert all(len(d) == self.N for d in self.designs), 'designs must have equal length'
        self.by_design = {int(k): list(v) for k, v in by_design.items()}
    @property
    def pairs(self): return [(j, r) for j, rs in self.by_design.items() for r in rs]
    def n_reads(self): return sum(len(v) for v in self.by_design.values())
    def split(self, frac=0.5, seed=1):
        """split by design into two halves (fit / evaluation)"""
        ids = np.array(sorted(self.by_design)); rng = np.random.default_rng(seed); rng.shuffle(ids)
        a = set(ids[: int(len(ids) * frac)].tolist())
        return (Reads(self.designs, {k: v for k, v in self.by_design.items() if k in a}),
                Reads(self.designs, {k: v for k, v in self.by_design.items() if k not in a}))
    def _data(self, max_reads=None, seed=0):
        p = self.pairs
        if max_reads and len(p) > max_reads:
            p = [p[i] for i in np.random.default_rng(seed).choice(len(p), max_reads, replace=False)]
        return _F.Data(self.designs, p)

def load_pairs(pairs_tsv, designs_fasta):
    """pairs_tsv: lines 'design_index<TAB>read' (0-based index into designs_fasta); '#' lines ignored."""
    designs = _read_fasta(designs_fasta); by = collections.defaultdict(list)
    for l in open(pairs_tsv):
        if l.startswith('#') or not l.strip(): continue
        t = l.rstrip('\n').split('\t'); by[int(t[0])].append(t[1].upper())
    return Reads(designs, by)

def load_clusters(path):
    """Clusters in the common 'evyat' format: design line, a '****' line, reads, then blank lines."""
    designs, by = [], {}
    L = [l.rstrip('\n') for l in open(path)]; i = 0
    while i < len(L):
        if not L[i].strip(): i += 1; continue
        d = L[i].strip().upper(); i += 1
        if i < len(L) and L[i].startswith('*'): i += 1
        rs = []
        while i < len(L) and L[i].strip(): rs.append(L[i].strip().upper()); i += 1
        by[len(designs)] = rs; designs.append(d)
    return Reads(designs, by)

def simulate(n_designs=500, N=110, reads_per_design=8, p_ins=0.005, p_del=0.01, p_sub=0.01, profile=None, seed=0):
    """Simulate reads from a position-dependent IDS channel (geometric insertions before every base and at the end,
    uniform inserted bases and substitutions). profile: optional callable i -> multiplier of the error rates."""
    rng = np.random.default_rng(seed)
    designs = [''.join(rng.choice(list(BASES), N)) for _ in range(n_designs)]
    mult = np.array([profile(i) if profile else 1.0 for i in range(N + 1)])
    by = {}
    for j, x in enumerate(designs):
        rs = []
        for _ in range(rng.poisson(reads_per_design)):
            y = []
            for i in range(N + 1):
                while rng.random() < p_ins * mult[i]: y.append(BASES[rng.integers(4)])
                if i == N: break
                u = rng.random()
                if u < p_del * mult[i]: continue
                if u < (p_del + p_sub) * mult[i]: y.append(rng.choice([b for b in BASES if b != x[i]]))
                else: y.append(x[i])
            rs.append(''.join(y))
        by[j] = rs
    return Reads(designs, by)

# ----------------------------------------------------------------------------------------------- channel
class Channel:
    """Fitted channel: per-position insertion (g, N+1 slots), deletion d and substitution s probabilities, inserted-base
    law u and substitution kernel K (4x4). mode 0: geometric number of insertions per slot."""
    def __init__(self, g, d, s, u, K, mode=0, meta=None):
        self.g, self.d, self.s = map(lambda a: np.asarray(a, float), (g, d, s))
        self.u = np.asarray(u, float); self.K = np.asarray(K, float).reshape(4, 4); self.mode = int(mode)
        self.meta = meta or {}
    @property
    def N(self): return len(self.d)
    def _P(self): return dict(g=self.g, d=self.d, s=self.s, u=self.u, K=self.K.ravel())
    def summary(self):
        return dict(N=self.N, p_ins=float(self.g[:-1].mean()), p_del=float(self.d.mean()), p_sub=float(self.s.mean()),
                    p_ins_trailing=float(self.g[-1]))
    def constant(self):
        """constant-rate symmetrized version (used by the exact block cap and certified rates)"""
        m = self.summary(); return (m['p_ins'], m['p_del'], m['p_sub'])
    def to_json(self):
        return dict(mode=self.mode, g=self.g.tolist(), d=self.d.tolist(), s=self.s.tolist(), u=self.u.tolist(),
                    K=self.K.ravel().tolist(), meta=self.meta)
    def save(self, path): json.dump(self.to_json(), open(path, 'w'), indent=1)
    @classmethod
    def load(cls, path):
        m = json.load(open(path))
        return cls(m['g'], m['d'], m['s'], m['u'], m['K'], m.get('mode', 0), m.get('meta'))

def fit_channel(reads, positional=True, smooth=2.0, iters=25, max_reads=40000, seed=0):
    """EM fit on the alignment lattice. Returns a Channel; meta holds the validation log-likelihood."""
    fit_part, ev_part = reads.split(0.5, seed + 1)
    df = fit_part._data(max_reads, seed); de = ev_part._data(max_reads, seed)
    kw = dict(positional=True, trailing=True, smooth=smooth) if positional else \
        dict(positional=False, free_u=False, free_K=False, trailing=False)
    mode = 0
    P, tot, _ = _F.fit(df, mode=mode, iters=iters, **kw)
    _, llv, _ = _F.estep(de, P, mode, accumulate=False)
    return Channel(P['g'], P['d'], P['s'], P['u'], P['K'], mode,
                   meta=dict(ll_val=float(np.mean(llv[np.isfinite(llv)])), n_fit=int(df.R), n_val=int(de.R)))

# ----------------------------------------------------------------------------------------------- theory
def uniqueness_length(ch):
    """Largest prefix length n for which Theorem 2 (unique, permutation-invariant optimal input) is certified."""
    g, d, s = ch.g, ch.d, ch.s; best = 0
    for n in range(1, ch.N + 1):
        gs = np.r_[g[:n], g[-1]]
        a = np.prod(1 - gs) * np.prod(1 - d[:n]); lam = np.prod(1 - 4 * (s[:n] / (1 - d[:n])) / 3)
        law = np.ones(1)
        for gi in gs: law = np.convolve(law, (1 - gi) * gi ** np.arange(12))
        for di in d[:n]: law = np.convolve(law, [di, 1 - di])
        if a * lam > law[n] - a: best = n
        else: break
    return best

def block_cap(ch, n=5):
    """Proposition 1: C_N/N <= (floor(N/n) C_n + C_{N mod n})/N for the constant-rate symmetrized channel, with C_n
    computed exactly by Blahut-Arimoto over orbits of base permutations (n <= 5; n = 5 takes ~25 s)."""
    from ba_small import capacity
    cap = {}
    for m in sorted({n, ch.N % n} - {0}):
        I, U, it, nr = capacity(m, ch.constant()); cap[m] = U
    q, r = divmod(ch.N, n)
    return (q * cap[n] + (cap[r] if r else 0)) / ch.N

def bounds(ch, ks=(1, 2, 3), with_block_cap=False):
    """Theorem 1 lower/upper bounds on C^(k)/N for the fitted channel, the single-read closed-form lower bound,
    the uniqueness length of Theorem 2 and (optionally) the block cap of Proposition 1."""
    P = ch._P(); md = 'geom' if ch.mode == 0 else 'single'
    S = _TG.sandwich(P, md, ks=list(ks)); G = _TG.thmG(P, md)
    out = dict(Delta=S['Delta'], single_read_lower=G['lb'],
               rows=[dict(k=r['k'], lower=r['lb_mono'], upper=r['ub']) for r in S['rows']],
               uniqueness_length=uniqueness_length(ch), N=ch.N)
    if with_block_cap: out['block_cap'] = block_cap(ch)
    return out

# ----------------------------------------------------------------------------------------------- rates from reads
def air(reads, ch, max_reads=40000, seed=0):
    """Achievable information rate of one read, measured on reads with the fitted channel as decoding metric
    (mismatched decoding with i.i.d. uniform codebooks). Returns (rate, standard error)."""
    d = reads._data(max_reads, seed)
    a, se, _ = _F.air(d, ch._P(), ch.mode)
    return a, se

# ----------------------------------------------------------------------------------------------- pool and cost
def coverage_law(abundance, coverage, kmax=200):
    """Distribution of the number of reads per strand at mean coverage c, for relative abundances w (Poisson mixture)."""
    return _P.coverage_law(np.asarray(abundance, float), coverage, kmax)

def pool_rate(rate_by_reads, abundance, coverage, n_strands=None, index_cost=True):
    """Pool-level rate sum_k pi_c(k) R_k minus the index cost (1 - pi_c(0)) log2(M)/N (if n_strands and N given as
    rate_by_reads['N'])."""
    curve = {int(k): v for k, v in rate_by_reads.items() if k != 'N'}
    pi = coverage_law(abundance, coverage)
    r = _P.pool_rate(curve, pi)
    if index_cost and n_strands and 'N' in rate_by_reads:
        r -= _P.index_cost(n_strands, rate_by_reads['N'], pi[0])
    return r

def cost_optimum(rate_by_reads, abundance, rho, N, primer_nt=40, n_strands=1e6, coverages=None):
    """Cost per stored bit, in units of the synthesis cost of one nucleotide, minimized over mean coverage c:
    cost(c) = (N + P)(1 + rho c) / (N R(c)), rho = (number of reads-outs x sequencing cost per nt) / synthesis cost per nt."""
    cs = np.r_[np.arange(1, 10, 0.25), np.arange(10, 80, 1)] if coverages is None else np.asarray(coverages)
    rr = dict(rate_by_reads); rr['N'] = N
    R = np.array([pool_rate(rr, abundance, c, n_strands) for c in cs])
    cost = (N + primer_nt) * (1 + rho * cs) / (N * np.maximum(R, 1e-9)); cost[R <= 0.05] = np.inf
    k = int(np.argmin(cost))
    return dict(coverage=float(cs[k]), density=float(R[k]), cost_per_bit=float(cost[k]))

# ----------------------------------------------------------------------------------------------- decoding
def decode_experiment(reads, ch, rate, coverage, method='turbo', n_strands=1500, pilot_every=0, seed=1):
    """Store a random file in an IRA code spread over n_strands of the given designs (coset construction), sample reads
    at the given mean coverage and decode. method: 'turbo' (iterative soft receiver), 'soft', 'cons_soft', 'cons_hard'.
    Returns dict(ok, info_err, mean_cov, dropout, density)."""
    import tempfile, os
    from decode_demo import Experiment
    with tempfile.TemporaryDirectory() as t:
        pf = os.path.join(t, 'pairs')
        with open(pf, 'w') as f:
            for j, r in reads.pairs: f.write(f'{j}\t{r}\n')
        with open(pf + '.ref.fa', 'w') as f:
            for j, dsg in enumerate(reads.designs): f.write(f'>{j}\n{dsg}\n')
        mj = os.path.join(t, 'm.json')
        json.dump(dict(models=dict(geom_pos_full=dict(mode=ch.mode, g=ch.g.tolist(), d=ch.d.tolist(), s=ch.s.tolist(),
                                                      u=ch.u.tolist(), K=ch.K.ravel().tolist()))), open(mj, 'w'))
        ex = Experiment('x', pf, mj, S=n_strands)
        ex.setup_code(rate, pilot_every=pilot_every)
        r = ex.run(coverage, seed, method)
    r['density'] = ex.density
    return r
