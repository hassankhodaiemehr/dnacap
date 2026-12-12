"""Map trimmed/merged reads to design references and extract the payload segment of each read.

usage: prep_map.py design.fa reads.fq.gz out.pairs [nmax] [nref_subset] [skip_reads]
- constant primer regions (positions where >90% of designs share a base, contiguous from either end) are removed;
- each read is oriented as its reference; the payload is located by semi-global alignment (read ends free);
- 'full' flags reads whose alignment has no large terminal gaps (truncated strands are flagged, not fitted).
output lines: ref_idx \t payload_read \t full ; header lines start with '#'; refs written to out.ref.fa (payload only)
"""
import sys, gzip, mappy, edlib, numpy as np, collections, re, json
import scipy.sparse as sp
fa, fq, out = sys.argv[1], sys.argv[2], sys.argv[3]
nmax = int(sys.argv[4]) if len(sys.argv) > 4 else 300000
nsub = int(sys.argv[5]) if len(sys.argv) > 5 else 0
skip = int(sys.argv[6]) if len(sys.argv) > 6 else 0
refs = [l.strip() for l in open(fa) if l.strip() and not l.startswith('>')]
Nfull = collections.Counter(map(len, refs)).most_common(1)[0][0]
refs = [r for r in refs if len(r) == Nfull]
_r = np.random.default_rng(5).choice(len(refs), min(20000, len(refs)), replace=False)
A = np.array([list(refs[i].encode()) for i in _r], np.uint8)
cons = [collections.Counter(A[:, j]).most_common(1)[0][1] / len(A) for j in range(Nfull)]
a = 0
while a < Nfull and cons[a] > 0.9: a += 1
b = 0
while b < Nfull - a and cons[Nfull - 1 - b] > 0.9: b += 1
pay = [r[a:Nfull - b] for r in refs]; N = len(pay[0])
rng = np.random.default_rng(0)
sub = set(rng.choice(len(refs), nsub, replace=False).tolist()) if nsub else None
with open(out + '.ref.fa', 'w') as f:
    for i, r in enumerate(pay): f.write(f'>{i}\n{r}\n')
tmp = out + '.fullref.fa'
with open(tmp, 'w') as f:
    for i, r in enumerate(refs): f.write(f'>{i}\n{r}\n')
al = mappy.Aligner(tmp, preset='sr', k=11 if Nfull < 100 else 15, w=5 if Nfull < 100 else 10)
comp = str.maketrans('ACGT', 'TGCA')
# k-mer voting fallback for reads the minimiser mapper misses (avoids biasing towards low-error reads)
KV = 8 if Nfull <= 100 else 10
LUT = np.full(256, -1, np.int64)
for c, v in zip(b'ACGT', range(4)): LUT[c] = v
def kmers(s):
    a = LUT[np.frombuffer(s.encode(), np.uint8)]
    if len(a) < KV or (a < 0).any(): return np.zeros(0, np.int64)
    w = np.lib.stride_tricks.sliding_window_view(a, KV)
    return np.unique(w @ (4 ** np.arange(KV - 1, -1, -1)))
rows, cols = [], []
for i, r in enumerate(refs):
    km = kmers(r); rows.append(np.full(len(km), i)); cols.append(km)
KM = sp.csr_matrix((np.ones(sum(map(len, rows))), (np.concatenate(rows), np.concatenate(cols))), shape=(len(refs), 4 ** KV)).T.tocsr()
def vote(s):
    best = (0, -1, 1)
    for strand, q in ((1, s), (-1, s.translate(comp)[::-1])):
        km = kmers(q)
        if len(km) == 0: continue
        sc = np.asarray(KM[km].sum(0)).ravel(); j = int(sc.argmax())
        if sc[j] > best[0]: best = (sc[j], j, strand)
    return best
st = collections.Counter(); ed = []
with gzip.open(fq, 'rt') as f, open(out, 'w') as g:
    g.write(f'#N={N} Nfull={Nfull} primer5={a} primer3={b}\n')
    for k, line in enumerate(f):
        if k % 4 != 1: continue
        if k // 4 < skip: continue
        st['reads'] += 1
        if st['kept'] >= nmax: break
        s = line.strip()
        if len(s) < 0.75 * N or len(s) > 3 * Nfull + 30: st['len'] += 1; continue
        hits = list(al.map(s))
        if hits:
            ri = int(hits[0].ctg); strand = hits[0].strand
        else:
            sc, ri, strand = vote(s.replace('N', 'A'))
            if ri < 0 or sc < 3: st['unmapped'] += 1; continue
            st['voted'] += 1
        if sub is not None and ri not in sub: st['notsub'] += 1; continue
        if strand < 0: s = s.translate(comp)[::-1]
        r = pay[ri]
        al2 = edlib.align(r, s, mode='HW', task='locations')
        e = al2['editDistance']
        if e > 0.35 * N: st['edit'] += 1; continue
        b0, b1 = al2['locations'][0]; s = s[b0:b1 + 1]
        if 'N' in s: st['hasN'] += 1; continue
        cg = edlib.align(s, r, task='path')['cigar']
        ops = ''.join(op * int(n) for n, op in re.findall(r'(\d+)([=XID])', cg))
        ro = [c for c in ops if c != 'I']
        full = int(ro[:10].count('D') <= 3 and ro[-10:].count('D') <= 3 and ro[0] != 'D' and ro[-1] != 'D')
        ed.append(e); st['kept'] += 1; st['full'] += full
        g.write(f'{ri}\t{s}\t{full}\n')
st.update(N=N, Nfull=Nfull, primer5=a, primer3=b, refs=len(refs), mean_ed_per_nt=float(np.mean(ed) / N) if ed else None)
json.dump(dict(st), open(out + '.stats.json', 'w'))
print(dict(st))
