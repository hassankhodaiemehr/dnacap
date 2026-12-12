"""Generate LaTeX tables and number macros for the NCS draft."""
import json, os, numpy as np
OUT = './ncs/'
R = json.load(open('results_all.json')); A = json.load(open('audit.json')); D = json.load(open('design.json'))
P = './data/proc/'
by = {r['name']: r for r in R}
def soft(r, k): return r['air_soft'].get(str(k), r['air_soft'].get(k))
def hard(r, k): return r['air_hard'].get(str(k), r['air_hard'].get(k, 0.0))

# ---------------- Table 1 ----------------
L = [r'\begin{table}[t]\centering\small', r'\caption{\textbf{Datasets, fitted channels and single-read bounds.} '
     r'\(N\): payload length (primers removed); usable: fraction of mapped reads covering the full payload; rates: '
     r'mean per-position insertion, deletion and substitution probabilities of the positional model; LB, UB: bounds of '
     r'Theorem~1 (bits/nt, one read); AIR\(_1\): measured single-read rate; \(\Delta\): synchronization term.}\label{tab:data}',
     r'\setlength{\tabcolsep}{3.5pt}\begin{tabular}{llrrrrrrrrr}\toprule',
     r'Dataset & Technology & \(N\) & usable & \(\bar g\) & \(\bar d\) & \(\bar s\) & LB & AIR\(_1\) & UB & \(\Delta\)\\\midrule']
for r in R:
    L.append(f"{r['label']} & {r['synthesis'].split(' (')[0]}/{r['sequencing']} & {r['N']} & {r['full_frac']:.2f} & "
             f"{r['pi']:.4f} & {r['pd']:.4f} & {r['ps']:.4f} & {r['thmG']:.3f} & {r['air1']:.3f} & {r['ub1']:.3f} & {r['Delta']:.3f}\\\\")
L += [r'\bottomrule\end{tabular}\end{table}']
open(OUT + 'tab_data.tex', 'w').write('\n'.join(L) + '\n')

# ---------------- Table 2 ----------------
L = [r'\begin{table}[t]\centering\small', r'\caption{\textbf{Published systems against the capacity of their own operating point.} '
     r'\(R\): reported net density (bits/nt); \(c\): reported coverage (reads per strand); \(M\), \(N\): strand count and '
     r'payload length; limits: index-adjusted pool-level capacity, lower--upper, computed with the public dataset of the '
     r'same technology (proxy); efficiency: \(R\) divided by the upper limit. '
     r'\(^\dagger\)Coverage of the sequenced sample, not the minimum required for decoding.}\label{tab:audit}',
     r'\setlength{\tabcolsep}{4pt}\begin{tabular}{lrrrrlcr}\toprule',
     r'System & \(R\) & \(c\) & \(M\) & \(N\) & proxy & limits & efficiency\\\midrule']
lab = {r['name']: r['label'] for r in R}
for a in A['audit']:
    w = a['work'].replace('arXiv:2410.04886', 'Ding et al. 2024')
    dag = r'\(^\dagger\)' if a.get('cov_note') else ''
    L.append(f"{w} & {a['R']:.2f} & {a['cov']:g}{dag} & {a['M']:,} & {a['N']} & {lab.get(a['proxy_used'], 'array (3 datasets)')} & "
             f"{a['lim_lo_idx']:.2f}--{a['lim_up_idx']:.2f} & " + (f"{100 * a['eff_up_idx']:.0f}" if round(100*a['eff_up_idx'])==round(100*a['eff_hi']) else f"{100 * a['eff_up_idx']:.0f}--{100 * min(1, a['eff_hi']):.0f}") + "\\%\\\\")
L += [r'\bottomrule\end{tabular}\end{table}']
open(OUT + 'tab_audit.tex', 'w').write('\n'.join(L) + '\n')

# ---------------- numbers ----------------
def nm(k, v): return f'\\newcommand{{\\{k}}}{{{v}}}\n'
arr = [r for r in R if r['group'] == 'array']; pho = [r for r in R if r['group'] == 'photo' and r['name'] != 'antk_f2']; nan_ = [r for r in R if r['group'] == 'nanopore']
rng = lambda xs, f='{:.3f}': f.format(min(xs)) + '--' + f.format(max(xs)) if len(xs) > 1 else f.format(xs[0])
s = ''
s += nm('NDS', len(R))
s += nm('DeltaArray', rng([r['Delta'] for r in arr], '{:.3f}'))
s += nm('DeltaPhoto', rng([r['Delta'] for r in pho], '{:.2f}'))
s += nm('DeltaNano', rng([r['Delta'] for r in nan_], '{:.2f}'))
s += nm('AirPhoto', rng([r['air1'] for r in pho], '{:.2f}'))
s += nm('AirNano', rng([r['air1'] for r in nan_], '{:.2f}'))
s += nm('LLGainMin', f"{min(r['ll_gain'] for r in R):.2f}"); s += nm('LLGainMax', f"{max(r['ll_gain'] for r in R):.1f}")
s += nm('AgedFull', f"{100 * by['meiser_aged']['full_frac']:.0f}"); s += nm('UnagedFull', f"{100 * by['meiser_unaged']['full_frac']:.0f}")
s += nm('AirArrayFive', rng([max(v for k, v in r['air_hard'].items() if int(k) <= 5) for r in arr], '{:.3f}'))
m = by['meiser_unaged']
s += nm('AirHardTwo', f"{max(hard(m, 1), hard(m, 2)):.3f}"); s += nm('AirSoftTwo', f"{soft(m, 2):.3f}")
s += nm('SoftGapTwo', f"{m['ub']['2'] - soft(m, 2):.3f}")
gaps = []
for r in arr:
    if r['name'] in A['pool'] and r['name'] in ('song_0d', 'organick'):
        gaps += [v['up'] - v['lo'] for v in A['pool'][r['name']].values()]
s += nm('PoolGap', f"{max(gaps):.2f}")
s += nm('PoolGapMeiser', f"{max(v['up'] - v['lo'] for v in A['pool']['meiser_unaged'].values()):.2f}")
h2 = lambda r: max(hard(r, 1), hard(r, 2))
s += nm('HardTwoPhoto', rng([h2(r) for r in pho], '{:.2f}')); s += nm('SoftTwoPhoto', rng([soft(r, 2) for r in pho], '{:.2f}'))
s += nm('SoftThreePhoto', rng([soft(r, 3) for r in pho], '{:.2f}')); s += nm('HardThreePhoto', rng([max(hard(r, 1), hard(r, 2), hard(r, 3)) for r in pho], '{:.2f}'))
s += nm('HardTwoNano', rng([h2(r) for r in nan_], '{:.2f}')); s += nm('SoftTwoNano', rng([soft(r, 2) for r in nan_], '{:.2f}'))
s += nm('SoftTwoArray', rng([soft(r, 2) for r in arr], '{:.3f}')); s += nm('HardTwoArray', rng([h2(r) for r in arr], '{:.3f}'))
sp = A['pool']['song_0d']
s += nm('PoolTwo', f"{sp['2']['lo']:.2f}--{sp['2']['up']:.2f}"); s += nm('PoolThree', f"{sp['3']['lo']:.2f}--{sp['3']['up']:.2f}"); s += nm('PoolFive', f"{sp['5']['lo']:.2f}--{sp['5']['up']:.2f}")
eff = [a['eff_up_idx'] for a in A['audit']]
s += nm('EffMin', f"{100 * min(eff):.0f}"); s += nm('EffMax', f"{100 * min(1, max(a['eff_hi'] for a in A['audit'])):.0f}")
ea = {a['work']: a for a in A['audit']}
s += nm('EffErlich', f"{100 * ea['Erlich 2017']['eff_up_idx']:.0f}--{100 * ea['Erlich 2017']['eff_hi']:.0f}")
s += nm('EffDingA', f"{100 * ea['arXiv:2410.04886 (scheme 1)']['eff_up_idx']:.0f}--{100 * min(1, ea['arXiv:2410.04886 (scheme 1)']['eff_hi']):.0f}"); s += nm('EffDingB', f"{100 * ea['arXiv:2410.04886 (scheme 2)']['eff_up_idx']:.0f}--{100 * min(1, ea['arXiv:2410.04886 (scheme 2)']['eff_hi']):.0f}")
hr = [ea[w]['lim_up_idx'] - ea[w]['R'] for w in ['Erlich 2017', 'arXiv:2410.04886 (scheme 1)', 'arXiv:2410.04886 (scheme 2)']]
s += nm('HeadroomMin', f"{min(hr):.2f}"); s += nm('HeadroomMax', f"{max(hr):.2f}")
for k, v in D.items():
    nmk = 'Nstar' + ''.join(w.capitalize() for w in k.replace('meiser_', '').split('_')).replace('0', 'Zero').replace('3', 'Three').replace('1', 'One')
    s += nm(nmk, v['Nstar'])
open(OUT + 'numbers.tex', 'w').write(s)
print(s)

# ---------------- Supplementary Table S1 ----------------
import audit as AU
SRC = {'song_0d': 'figshare 10.6084/m9.figshare.17193170', 'organick': 'github.com/uwmisl/data-nbt17 (id20)',
       'meiser_unaged': 'figshare 10.6084/m9.figshare.21070684', 'meiser_repaired': 'figshare 10.6084/m9.figshare.21070684',
       'meiser_aged': 'figshare 10.6084/m9.figshare.21070684', 'lietard_capped': 'ENA PRJEB43002', 'lietard_normal': 'ENA PRJEB43002',
       'lietard_spaced': 'ENA PRJEB43002', 'antk_f1': 'figshare 10.6084/m9.figshare.c.5128901',
       'cnr': 'github.com/microsoft/clustered-nanopore-reads-dataset', 'chandak0': 'github.com/shubhamchandak94/nanopore\\_dna\\_storage\\_data',
       'song_28d': 'figshare 10.6084/m9.figshare.17193170', 'song_56d': 'figshare 10.6084/m9.figshare.17192639',
       'song_70d': 'figshare 10.6084/m9.figshare.17192639', 'antk_f2': 'figshare 10.6084/m9.figshare.c.5128901',
       'dnaf_nano': 'Zenodo 10.5281/zenodo.13896773', 'dnaf_illu': 'Zenodo 10.5281/zenodo.13896773'}
L = [r'\section*{Supplementary Note 2: Datasets}', r'\begin{table}[h]\centering\scriptsize',
     r'\caption{\textbf{Public datasets used.} Reads: reads assigned to designs and used (all, full-payload); '
     r'\(\Delta\ell\): held-out log-likelihood gain of the positional over the symmetric model (nats/read); '
     r'abundance: coefficient of variation of read counts per design and fraction of designs without reads in the full sample.}',
     r'\setlength{\tabcolsep}{3pt}\begin{tabular}{llrrrrl}\toprule',
     r'Dataset & Source & designs & reads (full) & \(\Delta\ell\) & CV / dropout & \\\midrule']
for r in R:
    w = AU.abundance(r['name']); cv = w.std() / w.mean(); z = (w == 0).mean()
    nref = sum(1 for l in open(P + r['name'] + ('.pp' if r['name'] != 'cnr' else '.pairs') + '.ref.fa') if l.startswith('>'))
    L.append(f"{r['label']} & {SRC[r['name']]} & {nref:,} & {r['reads']:,} ({int(r['reads'] * r['full_frac']):,}) & {r['ll_gain']:.2f} & {cv:.2f} / {100 * z:.1f}\\% &\\\\")
L += [r'\bottomrule\end{tabular}\end{table}',
      r'Organick: 6{,}000 randomly chosen designs of 607{,}150 in file id20, with all their reads among the first 7.2 million; '
      r'Song: 8{,}000 randomly chosen designs of 210{,}000; Chandak: experiment 0 (1{,}466 designs). '
      r'For Organick, Song and Chandak the abundance is estimated from the analysed reads and includes Poisson sampling noise, '
      r'which makes the pool-level limits slightly conservative.']
open(OUT + 'supp_data.tex', 'w').write('\n'.join(L) + '\n')

# ---------------- Supplementary Table S2: joint vs consensus ----------------
SG = json.load(open('softgain.json'))
L = [r'\begin{table}[h]\centering\scriptsize', r'\caption{\textbf{Joint soft decoding versus consensus.} Measured AIRs (bits/nt) '
     r'for \(k=2,3\) reads, and the pool-level lower limit at mean coverage \(c\) with consensus only and with joint decoding '
     r'of up to three reads.}', r'\begin{tabular}{lrrrrrrrr}\toprule',
     r'& \multicolumn{2}{c}{\(k=2\)} & \multicolumn{2}{c}{\(k=3\)} & \multicolumn{2}{c}{pool, \(c=3\)} & \multicolumn{2}{c}{pool, \(c=5\)}\\',
     r'Dataset & cons. & joint & cons. & joint & cons. & joint & cons. & joint\\\midrule']
for r in R:
    if r['name'] not in SG or not r['air_hard']: continue
    g = {c: (a, b) for c, a, b in SG[r['name']]}
    h2 = max(hard(r, 1), hard(r, 2)); h3 = max(h2, hard(r, 3))
    F = lambda v: '--' if v is None or v == 0 else f'{v:.3f}'
    L.append(f"{r['label']} & {F(h2)} & {F(soft(r, 2))} & {F(h3)} & {F(soft(r, 3))} & {g[3][0]:.3f} & {g[3][1]:.3f} & {g[5][0]:.3f} & {g[5][1]:.3f}\\\\")
L += [r'\bottomrule\end{tabular}\end{table}']
open(OUT + 'supp_data.tex', 'a').write('\n'.join(L) + '\n')

# ---------------- Table 3: decoder on real reads ----------------
import glob
from pool import coverage_law
def climit(name, dens, key):
    r = AU.R[name]; w = AU.abundance(name)
    for c in np.arange(0.5, 60, 0.1):
        p = AU.pool(r, w, c)
        if p[key] >= dens: return round(float(c), 1)
    return None
DL = {'meiser_unaged': 'Meiser unaged', 'song_0d': 'Song 0 d', 'organick': 'Organick id20', 'cnr': 'Microsoft CNR',
      'antk_f1': 'Antkowiak File 1', 'lietard_capped': 'Lietard capped', 'chandak0': 'Chandak exp. 0',
      'dnaf_nano': 'DNAformer nanopore', 'dnaf_illu': 'DNAformer Illumina'}
decs = [json.load(open(f)) | {'clus': f.endswith('_clus.json')} for f in sorted(glob.glob('dec_*.json'))]
L = [r'\begin{table}[t]\centering\small', r'\caption{\textbf{Decoding real reads.} Mean reads per strand at which the file '
     r'(an IRA codeword spread over 1{,}500 strands) is recovered in at least two of three read subsamples. '
     r'Density: information bits per payload nucleotide, pilots included. Cluster: reads grouped by their design '
     r'(ideal) or by design-free clustering (real; for the DNAformer data, the binning released with the data); empty: not run. '
     r'Limit: smallest mean coverage at which the pool-level upper limit reaches the density (no receiver can do better) '
     r'and at which the measured-AIR lower limit does. ---: not reached up to the largest coverage available (in brackets).}\label{tab:decoder}',
     r'\setlength{\tabcolsep}{3.5pt}\begin{tabular}{llcccccc}\toprule',
     r'Dataset & density & cluster & hard cons. & soft cons. & per-read soft & iterative & limit (UB / LB)\\\midrule']
num = {}
for d in decs:
    if d['name'] not in DL: continue
    m = d['methods']
    def f(k):
        if k not in m: return ''
        v = m[k]['cmin']
        if v is None:
            mx = max([float(c) for c in m[k]['trials']] + [0]); return f'--- ({mx:g})'
        return f'{v:g}'
    try: cu = climit(d['name'], d['density'], 'up'); cl_ = climit(d['name'], d['density'], 'lo')
    except Exception: cu = cl_ = None
    clus = 'real' if (d['clus'] or d['name'].startswith('dnaf')) else 'ideal'
    L.append(f"{DL[d['name']]} & {d['density']:.2f} & {clus} & {f('cons_hard')} & {f('cons_soft')} & {f('soft')} & {f('turbo')} & {cu if cu else '--'} / {cl_ if cl_ else '--'}\\\\")
    num[d['name'] + ('_clus' if d['clus'] else '')] = dict(density=d['density'], **{k: m[k]['cmin'] for k in m}, lim_up=cu, lim_lo=cl_)
L += [r'\bottomrule\end{tabular}\end{table}']
open(OUT + 'tab_decoder.tex', 'w').write('\n'.join(L) + '\n')
json.dump(num, open('decoder_summary.json', 'w'), indent=1)
print(json.dumps(num, indent=0))

# ---------------- Supplementary Table S3: shared errors and clustering ----------------
L = [r'\begin{table}[h]\centering\scriptsize', r'\caption{\textbf{Shared errors between reads of the same strand.} '
     r'Observed probability that an error event of one read recurs in another read of the same design, control probability '
     r'for a read of another design at the same position, and the normalized excess.}', r'\begin{tabular}{lrrrr}\toprule',
     r'Dataset & designs & observed & control & excess\\\midrule']
lab = {r['name']: r['label'] for r in R}
for r in R:
    f = f"shared_{r['name']}.json"
    if not os.path.exists(f): continue
    d = json.load(open(f))
    L.append(f"{r['label']} & {d['designs']} & {d['obs']:.3f} & {d['ctrl']:.3f} & {100 * d['rho']:.1f}\\%\\\\")
L += [r'\bottomrule\end{tabular}\end{table}']
open(OUT + 'supp_data.tex', 'a').write('\n'.join(L) + '\n')

for fn in ['tab_data.tex', 'tab_decoder.tex', 'tab_audit.tex']:
    t = open(OUT + fn).read()
    if 'resizebox' not in t:
        t = t.replace(r'\begin{tabular}', r'\resizebox{\textwidth}{!}{\begin{tabular}', 1).replace(r'\end{tabular}', r'\end{tabular}}', 1)
    open(OUT + fn, 'w').write(t)
t = open(OUT + 'supp_data.tex').read()
if 'resizebox' not in t:
    t = t.replace(r'\begin{tabular}', r'\resizebox{\textwidth}{!}{\begin{tabular}').replace(r'\end{tabular}', r'\end{tabular}}')
open(OUT + 'supp_data.tex', 'w').write(t)

# ---------------- theory per dataset (Supplementary Table S4) and macros ----------------
TH = json.load(open('theory_ds.json')); UQ = json.load(open('uniq_pos.json')); BE = json.load(open('bench.json'))
def cert(t, k):
    c = t['cert'].get(str(k), t['cert'].get(k)); return c
L = [r'\begin{table}[h]\centering\scriptsize', r'\caption{\textbf{Theory for the fitted channels.} Constant-rate (symmetric) model: '
     r'Theorem~1 lower bound for the uniform input, certified rate of the uniform input (Proposition~2, \(n=2\times10^4\), '
     r'confidence \(1-10^{-3}\)), block cap \(C_5/5\) (Proposition~1), genie bound \(B_1\); two reads where computed '
     r'(\(n=3{,}000\)). \(N^\star\): largest prefix length for which Theorem~2 holds for the symmetrized positional model '
     r'(equal to \(N\): holds over the full payload).}', r'\begin{tabular}{lrcccccccr}\toprule',
     r'Dataset & \(N\) & \((\pi_{\rm i},p_{\rm d},p_{\rm s})\) & Thm.~1 & certified, 1 read & \(C_5/5\) & \(B_1\) & certified, 2 reads & \(B_2\) & \(N^\star\)\\\midrule']
lab = {r['name']: r['label'] for r in R}
gaps = {}
for n, t in TH.items():
    c1 = cert(t, 1); c2 = cert(t, 2)
    ch = t['ch']
    L.append(f"{lab.get(n, n)} & {t['N']} & ({ch[0]:.4f}, {ch[1]:.4f}, {ch[2]:.4f}) & {t['thmA']:.3f} & [{c1['lo']:.3f}, {c1['hi']:.3f}] & {t['subcap']:.3f} & "
             f"{t['B']['1']:.3f} & {('[%.3f, %.3f]' % (c2['lo'], c2['hi'])) if c2 else '--'} & {t['B']['2']:.3f} & {UQ.get(n, {}).get('Nstar', '--')}\\\\")
    gaps[n] = dict(gap=t['subcap'] - c1['lo'], gain=t['B']['1'] - t['subcap'])
L += [r'\bottomrule\end{tabular}\end{table}']
open(OUT + 'supp_data.tex', 'a').write('\n'.join(L) + '\n')
grp = {r['name']: r['group'] for r in R}
def rngd(names, key, f='{:.3f}'):
    v = [gaps[n][key] for n in names if n in gaps]; return f.format(min(v)) + '--' + f.format(max(v))
arrn = [n for n in gaps if grp.get(n) == 'array']; agedn = [n for n in gaps if grp.get(n) == 'aged']; errn = [n for n in gaps if grp.get(n) in ('photo', 'nanopore')]
s = ''
s += nm('CapGapArray', rngd(arrn, 'gap')); s += nm('CapGapAged', rngd(agedn, 'gap', '{:.2f}')); s += nm('CapGapErr', rngd(errn, 'gap', '{:.2f}'))
s += nm('CapGainErr', rngd(errn, 'gain', '{:.2f}'))
# bench table
L = [r'\begin{table}[h]\centering\scriptsize', r'\caption{\textbf{Cost of the computational kernels} (one core of a cloud virtual machine). '
     r'Likelihood of a strand given \(k\) reads under the uniform input requires a \((k+1)\)-dimensional alignment lattice; '
     r'exact capacity requires all \(4^n\) inputs (orbits of base permutations) against \((4^{2n+1}-1)/3\) outputs.}',
     r'\begin{tabular}{lrrrrr}\toprule', r'\(N\) & \(W(y\mid x)\) & \(q(y)\), 1 read & \(q\), 2 reads & \(q\), 3 reads\\\midrule']
for row in BE['array']:
    q3 = f"{row['q3']:.2f} s" if 'q3' in row else '--'
    L.append(f"{row['N']} & {1e3 * row['W']:.3f} ms & {1e3 * row['q1']:.2f} ms & {row['q2']:.3f} s & {q3}\\\\")
L += [r'\midrule', r'\multicolumn{5}{l}{exact block capacity \(C_n\): ' + '; '.join(f"\\(n={b['n']}\\): {b['orbits']} orbits, {b['outputs']:,} outputs, {b['seconds']:.2g} s" for b in BE['ba']) + r'}\\',
      r'\multicolumn{5}{l}{EM (one E-step), per read, \(N=110\): ' + f"{1e3 * BE['em_per_read']:.2f} ms; soft detection per read: {1e3 * BE['detect_per_read']:.2f} ms; joint detection of two reads: {BE['detect_pair']:.3f} s" + r'}\\',
      r'\bottomrule\end{tabular}\end{table}']
open(OUT + 'supp_data.tex', 'a').write('\n'.join(L) + '\n')
s += nm('BenchQtwo', f"{BE['array'][2]['q2']:.2f}"); s += nm('BenchQthree', f"{BE['array'][1]['q3']:.0f}")
s += nm('BenchDetect', f"{1e3 * BE['detect_per_read']:.2f}"); s += nm('BenchEM', f"{1e3 * BE['em_per_read']:.2f}")
s += nm('BenchBA', f"{BE['ba'][-1]['seconds']:.0f}")
open(OUT + 'numbers.tex', 'a').write(s)
import re as _re
t = open(OUT + 'supp_data.tex').read()
t = t.replace(r'\resizebox{\textwidth}{!}{\begin{tabular}', r'\begin{tabular}').replace(r'\end{tabular}}', r'\end{tabular}')
t = t.replace(r'\begin{tabular}', r'\resizebox{\textwidth}{!}{\begin{tabular}').replace(r'\end{tabular}', r'\end{tabular}}')
open(OUT + 'supp_data.tex', 'w').write(t)
