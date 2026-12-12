"""Context dependence of errors: deletion and substitution rates per base as a function of the homopolymer run the base
belongs to (length 1, 2, >=3), and the rate of insertions that extend a homopolymer, from edlib alignments of reads to
their designs. Deletions inside a run are attributed to the run (their position inside the run is not identifiable).
Also reports the fraction of all deletions that fall in runs of length >= 2, observed vs. predicted by the fitted
position-only model (which assigns each base the per-position deletion rate)."""
import sys, json, re, collections, numpy as np, edlib
P = './data/proc/'

def runs(x):
    cls = np.zeros(len(x), int); i = 0
    while i < len(x):
        j = i
        while j + 1 < len(x) and x[j + 1] == x[i]: j += 1
        cls[i:j + 1] = min(j - i + 1, 3); i = j + 1
    return cls

def analyse(name, nmax=20000, seed=0):
    pf = P + (name + '.pp' if name != 'cnr' else 'cnr.pairs')
    refs = [l.strip() for l in open(pf + '.ref.fa') if not l.startswith('>')]; N = len(refs[0])
    pairs = []
    for l in open(pf):
        if l.startswith('#'): continue
        t = l.rstrip('\n').split('\t')
        if len(t) > 2 and t[2] == '0': continue
        pairs.append((int(t[0]), t[1]))
    rng = np.random.default_rng(seed)
    if len(pairs) > nmax: pairs = [pairs[i] for i in rng.choice(len(pairs), nmax, replace=False)]
    m = json.load(open(f'air_{name}.json'))['models']['geom_pos_full']; dpos = np.asarray(m['d'])
    base = np.zeros(4); dele = np.zeros(4); sub = np.zeros(4); hins = 0; ins = 0; slots = 0
    pred_del_run = 0.0; pred_del_all = 0.0
    for j, y in pairs:
        x = refs[j]; c = runs(x)
        if abs(len(y) - N) > 0.25 * N: continue
        cg = edlib.align(y, x, task='path', mode='NW')['cigar']
        if cg is None: continue
        i = k = 0
        for n, op in re.findall(r'(\d+)([=XID])', cg):
            n = int(n)
            if op == '=': i += n; k += n
            elif op == 'X':
                for t in range(n): sub[c[i + t]] += 1
                i += n; k += n
            elif op == 'D':                    # base of x missing from y
                for t in range(n): dele[c[i + t]] += 1
                i += n
            else:                              # inserted bases (in y)
                for t in range(n):
                    b = y[k + t]; ins += 1
                    if (i > 0 and x[i - 1] == b) or (i < N and x[i] == b): hins += 1
                k += n
        np.add.at(base, c, 1); slots += N + 1
        pred_del_run += dpos[c >= 2].sum(); pred_del_all += dpos.sum()
    r = dict(name=name, reads=len(pairs), N=N,
             del_rate={str(k): float(dele[k] / base[k]) for k in (1, 2, 3)}, sub_rate={str(k): float(sub[k] / base[k]) for k in (1, 2, 3)},
             frac_bases={str(k): float(base[k] / base[1:].sum()) for k in (1, 2, 3)},
             ins_rate=float(ins / slots), frac_ins_homopolymer=float(hins / max(ins, 1)),
             frac_del_in_runs_obs=float(dele[2:].sum() / max(dele[1:].sum(), 1)), frac_del_in_runs_pred=float(pred_del_run / pred_del_all))
    r['del_ratio_run3_vs_single'] = r['del_rate']['3'] / max(r['del_rate']['1'], 1e-12)
    return r

if __name__ == '__main__':
    out = {}
    for nm in sys.argv[1].split(','):
        out[nm] = analyse(nm); print(json.dumps(out[nm]), flush=True)
    json.dump(out, open('context.json', 'w'), indent=1)
