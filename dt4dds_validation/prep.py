"""Reads -> design-free clusters (adapter trimming, length filter, index clustering).
usage: python prep.py TAG [--pairs]   (--pairs also writes the reference-assisted pairs file used to fit the channel)
Outputs runs/TAG/clusters.json.gz {strand_id: [payload reads]}, prep_stats.json, and with --pairs cal.pairs(.ref.fa)."""
import sys, os, json, gzip, re, argparse, collections, numpy as np, edlib
from multiprocessing import Pool as MP
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, 'core'))
from dnastore import Pool

ADAPT = "AGATCGGAAGAGCACACGTCT"          # reverse complement of the reverse primer = start of read-through

def trim(r):
    a = edlib.align(ADAPT[:16], r, mode='HW', task='locations', k=3)
    if a['editDistance'] < 0: return r            # no read-through found: the insert fills the read
    return r[:a['locations'][0][0]]

_P = None
def _init(m):
    global _P
    _P = Pool(N=m['N'], S=m['S'], F=m['F'], rate=m['rate'], pilot_every=m['pilot_every'], L_I=m['L_I'], seed=m['pool_seed'])
def _cl(chunk):
    return _P.cluster(chunk)

if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('tag'); ap.add_argument('--pairs', action='store_true'); ap.add_argument('--workers', type=int, default=2)
    a = ap.parse_args(); d = os.path.join(HERE, 'runs', a.tag); m = json.load(open(os.path.join(d, 'meta.json')))
    L = m['L_I'] + m['N']; st = collections.Counter(); ins = []
    for i, l in enumerate(gzip.open(os.path.join(d, 'R1.fq.gz'), 'rt')):
        if i % 4 != 1: continue
        st['reads'] += 1; s = trim(l.strip())
        if 'N' in s: st['hasN'] += 1; continue
        if not (0.75 * L <= len(s) <= 1.35 * L): st['length_rejected'] += 1; continue
        ins.append(s)
    st['length_accepted'] = len(ins)
    chunks = [ins[k::a.workers * 8] for k in range(a.workers * 8)]
    with MP(a.workers, initializer=_init, initargs=(m,)) as mp: parts = mp.map(_cl, chunks)
    cl = collections.defaultdict(list)
    for p in parts:
        for k, v in p.items(): cl[int(k)] += v
    st['assigned'] = sum(map(len, cl.values())); st['strands_with_reads'] = len(cl); st['strands'] = m['F'] * m['S']
    designs = [x.strip() for x in open(os.path.join(d, 'designs.txt'))]
    pay = [x[m['L_I']:] for x in designs]
    json.dump({str(k): v for k, v in cl.items()}, gzip.open(os.path.join(d, 'clusters.json.gz'), 'wt'))
    if a.pairs:          # reference-assisted (calibration only): edit-distance filter and full-payload flag as for public data
        N = m['N']
        with open(os.path.join(d, 'cal.pairs'), 'w') as g:
            g.write(f'#N={N}\n')
            for k, v in cl.items():
                r = pay[k]
                for s in v:
                    al = edlib.align(r, s, mode='HW', task='locations')
                    if al['editDistance'] > 0.35 * N: st['edit_rejected'] += 1; continue
                    b0, b1 = al['locations'][0]; s2 = s[b0:b1 + 1]
                    cg = edlib.align(s2, r, task='path')['cigar']
                    ops = ''.join(op * int(n) for n, op in re.findall(r'(\d+)([=XID])', cg)); ro = [c for c in ops if c != 'I']
                    full = int(ro[:10].count('D') <= 3 and ro[-10:].count('D') <= 3 and ro[0] != 'D' and ro[-1] != 'D')
                    st['pairs'] += 1; st['full'] += full
                    g.write(f'{k}\t{s2}\t{full}\n')
        with open(os.path.join(d, 'cal.pairs.ref.fa'), 'w') as g:
            for k, r in enumerate(pay): g.write(f'>{k}\n{r}\n')
        # misassignment check (labels used only for scoring): read k's payload should match design k better than 0.35N
    json.dump(dict(st), open(os.path.join(d, 'prep_stats.json'), 'w'), indent=1)
    print(a.tag, dict(st))
