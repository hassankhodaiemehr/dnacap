"""Excess sharing of errors between reads of the same strand (PCR duplicates / shared synthesis molecules).
For each design with >= 2 full reads, error events (ref position, type, base) are extracted from alignments.
obs  = P(event of read A also present in read B), A, B random reads of the same design
ctrl = same probability when B is a read of another design that carries the same reference base context
       at that position (here: another design, same position; captures positional hot spots)
Excess sharing  rho = (obs - ctrl) / (1 - ctrl)  estimates the fraction of a read's errors that are shared
with another read of the same strand beyond chance.
"""
import sys, json, re, collections, numpy as np, edlib
name, pf = sys.argv[1], sys.argv[2]
refs = [l.strip() for l in open(pf + '.ref.fa') if not l.startswith('>')]
by = collections.defaultdict(list)
for l in open(pf):
    if l.startswith('#'): continue
    t = l.rstrip('\n').split('\t')
    if len(t) < 3 or t[2] == '1': by[int(t[0])].append(t[1])
def events(read, ref):
    cg = edlib.align(read, ref, task='path')['cigar']; i = j = 0; ev = set()
    for n, op in re.findall(r'(\d+)([=XID])', cg):
        n = int(n)
        if op == '=': i += n; j += n
        elif op == 'X':
            for t in range(n): ev.add((j + t, 'S', read[i + t]))
            i += n; j += n
        elif op == 'D':
            for t in range(n): ev.add((j + t, 'D', ''))
            j += n
        else: ev.add((j, 'I', read[i:i + n])); i += n
    return ev
rng = np.random.default_rng(0)
designs = [d for d, v in by.items() if len(v) >= 2]
designs = [designs[i] for i in rng.choice(len(designs), min(3000, len(designs)), replace=False)]
sh = tot = shc = totc = 0
for d in designs:
    v = by[d]; a, b = rng.choice(len(v), 2, replace=False)
    ea, eb = events(v[a], refs[d]), events(v[b], refs[d])
    sh += len(ea & eb); tot += len(ea)
    # control: read of another design, events compared position-wise (substitution bases compared literally)
    d2 = designs[rng.integers(len(designs))]
    if d2 == d: continue
    ec = events(by[d2][rng.integers(len(by[d2]))], refs[d2])
    ea_pos = {(p, t) for p, t, _ in ea if t != 'S'} | {(p, t, x) for p, t, x in ea if t == 'S'}
    ec_pos = {(p, t) for p, t, _ in ec if t != 'S'} | {(p, t, x) for p, t, x in ec if t == 'S'}
    ea_n = {(p, t) for p, t, _ in ea if t != 'S'} | {(p, t, x) for p, t, x in ea if t == 'S'}
    eb_n = {(p, t) for p, t, _ in eb if t != 'S'} | {(p, t, x) for p, t, x in eb if t == 'S'}
    shc += len(ea_pos & ec_pos); totc += len(ea_pos)
obs = sh / max(tot, 1); ctrl = shc / max(totc, 1)
res = dict(name=name, designs=len(designs), events=tot, obs=obs, ctrl=ctrl, rho=(obs - ctrl) / (1 - ctrl))
print(res); json.dump(res, open(f'shared_{name}.json', 'w'))
