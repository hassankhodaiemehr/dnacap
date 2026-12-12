"""Convert DNAformer binned files (reference, '*****', reads, blank) into pairs format; drop low-complexity filler designs."""
import sys, numpy as np, collections
src, out = sys.argv[1], sys.argv[2]
L = open(src).read().split('\n'); refs, clusters = [], []
i = 0
while i < len(L) - 1:
    if L[i + 1].startswith('****'):
        ref = L[i].strip(); j = i + 2; rs = []
        while j < len(L) and L[j].strip() and not (j + 1 < len(L) and L[j + 1].startswith('****')):
            rs.append(L[j].strip()); j += 1
        refs.append(ref); clusters.append(rs); i = j
    else: i += 1
N = collections.Counter(map(len, refs)).most_common(1)[0][0]
keep = [k for k, r in enumerate(refs) if len(r) == N and len({r[t:t + 8] for t in range(N - 7)}) >= 0.8 * (N - 7) and set(r) <= set('ACGT')]
print('designs', len(refs), 'kept (random-like)', len(keep), 'N', N, 'reads in kept', sum(len(clusters[k]) for k in keep))
with open(out + '.ref.fa', 'w') as f:
    for n, k in enumerate(keep): f.write(f'>{n}\n{refs[k]}\n')
with open(out, 'w') as g:
    g.write(f'#N={N}\n')
    for n, k in enumerate(keep):
        for r in clusters[k]:
            if set(r) <= set('ACGT') and 0.75 * N <= len(r) <= 1.5 * N: g.write(f'{n}\t{r}\t1\n')
