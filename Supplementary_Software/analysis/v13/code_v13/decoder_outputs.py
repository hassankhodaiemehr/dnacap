"""Table 3, decoder figure and SI table from the merged v13/v13b benchmark (99% Clopper-Pearson for every point)."""
import json, sys, numpy as np, matplotlib
from scipy.stats import beta
matplotlib.use('Agg'); import matplotlib.pyplot as plt
R, L = sys.argv[1], sys.argv[2]
M = json.load(open(f'{R}/decoder_merged.json'))
S = {'v13': json.load(open(f'{R}/v13/summary.json')), 'v13b': json.load(open(f'{R}/v13b/summary.json')), 'v12': json.load(open(f'{R}/v12_summary.json'))}
def cp(k, n, a=0.01):
    return (0.0 if k == 0 else beta.ppf(a / 2, k, n - k + 1)), (1.0 if k == n else beta.ppf(1 - a / 2, k + 1, n - k))
DS = [('song_0d', 'Song 0 d', 1.80, '3.2 / 3.3'), ('dnaf_illu', 'DNAformer Illumina', 1.80, '2.7 / 2.7'), ('organick', 'Organick id20\\(^\\ddagger\\)', 1.70, '2.9 / ---'),
      ('meiser_unaged', 'Meiser unaged\\(^\\ddagger\\)', 1.70, '2.7 / ---'), ('dnaf_nano', 'DNAformer nanopore', 1.44, '1.6 / 1.7'), ('cnr', 'Microsoft CNR', 1.44, '2.0 / 2.3'),
      ('chandak0', 'Chandak exp. 0', 0.96, '1.0 / 1.6'), ('antk_f1', 'Antkowiak File 1', 1.12, '1.1 / 3.6'), ('lietard_capped', 'Lietard capped', 1.12, '1.2 / 2.3')]
FAMS = ['turbo', 'tbma', 'abpoa', 'iterative', 'dnaformer']
def pts(b): return S[b['run']][f"{n}|{b['method']}"]['points']
# ---- table
rows = []
for n, lab, dens, lim in DS:
    cells = []
    for f in FAMS:
        if f not in M[n]: cells.append(''); continue
        b = M[n][f]['best']
        if not b['reached']: cells.append(f"--- ({b['maxcov']:g})"); continue
        p = [q for q in S[b['run']][f"{n}|{b['method']}"]['points'] if q['cov'] == b['thr']][0]
        mark = '' if f == 'turbo' else ('\\(^{\\rm d}\\)' if b['setting'] == 'dedup' else '')
        mark += '\\(^\\dagger\\)' if b['run'] == 'v12' else ''
        cells.append(f"{b['thr']:g}{mark} ({p['fails']}/{p['n']})")
    s = M[n]['_summary']; sv = f"{round(100 * s['saving'])}\\%" if s['saving'] > 0 else 'tie'
    rows.append(f"{lab} & {dens:.2f} & " + " & ".join(cells) + f" & {sv} & {lim}\\\\")
tab = r"""\begin{table}[!t]\centering\small
\caption{\textbf{Decoding files from real reads.} Nine of the seventeen datasets, one per technology and condition (choice in Methods). Smallest mean coverage (reads per strand; quarter-read grid near the threshold) at which the file error rate is below \(10\%\) with \(99\%\) confidence (exact Clopper--Pearson upper limit below \(10\%\) after at least \(60\) trials, and estimates below \(10\%\) at every higher coverage), with failures/trials at that coverage. Trials draw one of five independent strand sets of \(1{,}500\) designs, each with its own outer code, interleaver and message, and an independent read subsample. All receivers decode the same reads with the same outer code at the same net density (bits per payload nucleotide, pilots counted); on photolithographic and nanopore data our receiver and Trellis BMA use pilot bases and abPOA is pilot-anchored. Each receiver is reported at its better setting, with or without collapsing identical reads within a cluster (\(^{\rm d}\): with); our receiver always collapses them. \(^\dagger\)Without collapsing, from the earlier run (\(95\%\) intervals, half-read grid), for methods at least one read behind the best. Blank: not run (not competitive in the screening of Supplementary Table~\ref{stab:screen}). Saving: reduction in coverage relative to the best published method. Limit: smallest mean coverage at which the pool-level upper and lower limits reach the density. \(^\ddagger\)Designs without repeated bases: the density exceeds the ceiling \(\NoRepCeil\) of such designs, so these rows compare receivers on the same strands but are not achievable storage densities.}\label{tab:decoder}
\setlength{\tabcolsep}{3.2pt}\begin{adjustbox}{max width=\textwidth}\begin{tabular}{lrccccccc}\toprule
Dataset & density & this work & Trellis BMA & abPOA & Iterative & DNAformer & saving & limit (UB / LB)\\\midrule
""" + "\n".join(rows) + "\n\\bottomrule\\end{tabular}\\end{adjustbox}\\end{table}\n"
open(f'{L}/tab_decoder_nc.tex', 'w').write(tab)
# ---- figure
plt.rcParams.update({'font.size': 7, 'axes.titlesize': 7.5, 'axes.labelsize': 7, 'xtick.labelsize': 6.5, 'ytick.labelsize': 6.5, 'legend.fontsize': 6,
                     'axes.grid': True, 'grid.color': '#e4e3df', 'grid.linewidth': 0.5, 'xtick.direction': 'in', 'ytick.direction': 'in', 'pdf.fonttype': 42, 'font.family': 'DejaVu Sans'})
ST = {'turbo': ('this work', '#0b0b0b', 'o', '-'), 'tbma': ('Trellis BMA', '#2a78d6', 's', '-'), 'abpoa': ('abPOA', '#eb6834', '^', '--'),
      'iterative': ('Iterative reconstr.', '#1baf7a', 'v', ':'), 'dnaformer': ('DNAformer', '#8a4fbf', 'D', '-.')}
fig, axs = plt.subplots(3, 3, figsize=(7.08, 6.0))
for ax, (n, lab, dens, _) in zip(axs.ravel(), DS):
    for f in FAMS:
        if f not in M[n]: continue
        b = M[n][f]['best']; P = S[b['run']][f"{n}|{b['method']}"]['points']
        c = np.array([p['cov'] for p in P]); k = np.array([p['fails'] for p in P]); nn = np.array([p['n'] for p in P])
        fe = k / nn; ci = np.array([cp(a, bb) for a, bb in zip(k, nn)])
        l, col, mk, ls = ST[f]
        ax.errorbar(c, fe, yerr=[fe - ci[:, 0], ci[:, 1] - fe], color=col, marker=mk, ms=2.8, lw=1.0, ls=ls, capsize=1.3, elinewidth=0.6,
                    mfc=col if f == 'turbo' else 'white', label=l)
    ax.axhline(0.1, color='#9a9993', lw=0.7, ls=(0, (4, 2)))
    ax.set_title(f"{lab.split(chr(92))[0]}  ({dens:.2f} bits/nt)", loc='left'); ax.set_ylim(-0.03, 1.03)
for ax in axs[-1]: ax.set_xlabel('mean coverage (reads per strand)')
for ax in axs[:, 0]: ax.set_ylabel('file error rate')
H = {}
for ax in axs.ravel():
    for h, l in zip(*ax.get_legend_handles_labels()): H.setdefault(l, h)
fig.legend(list(H.values()), list(H.keys()), loc='upper center', ncol=5, bbox_to_anchor=(0.5, 1.025), frameon=False, fontsize=7)
fig.tight_layout(rect=(0, 0, 1, 0.975)); fig.savefig(f'{L}/figures/fig_decoder_fer.pdf', bbox_inches='tight'); fig.savefig(f'{L}/figures/fig_decoder_fer.png', dpi=300, bbox_inches='tight')
# ---- SI table: every curve of both settings
LAB = {n: lab.split('\\')[0] for n, lab, _, _ in DS}
MN = {'turbo': 'this work', 'tbma': 'Trellis BMA', 'tbma_pil': 'Trellis BMA (pilots)', 'abpoa': 'abPOA', 'abpoa_pil': 'abPOA (pilot-anchored)', 'iterative': 'Iterative reconstr.', 'dnaformer': 'DNAformer'}
rows = []
for n, _, _, _ in DS:
    for run, tag in (('v13', 'on'), ('v13b', 'off')):
        for m in MN:
            k = f'{n}|{m}'
            if k not in S[run]: continue
            v = S[run][k]; ptxt = '; '.join(f"{p['cov']:g}: {p['fails']}/{p['n']}" for p in v['points'])
            rows.append(f"{LAB[n]} & {MN[m]} & {tag} & {v['cov_fer10'] if v['cov_fer10'] is not None else '---'} & {ptxt}\\\\")
t = r"""{\scriptsize\setlength{\tabcolsep}{3pt}\begin{longtable}{@{}p{0.15\textwidth}p{0.17\textwidth}lr p{0.5\textwidth}@{}}
\caption{\textbf{File error rates of the decoding benchmark.} For each dataset, receiver and setting (identical reads collapsed within a cluster: on/off): coverage at which the file error rate is below \(10\%\) with \(99\%\) confidence (rule in Methods), and failures/trials at each coverage of the grid. The \(22{,}660\) trials of both runs are in the source data with their strand set. Collapsing identical reads removed the failure of our receiver on one Lietard strand set, whose 44 reads included 40 copies of one off-target molecule; it made vote-based reconstruction worse on Illumina data, where identical reads are mostly correct copies, and DNAformer failed at every coverage tested with it on the DNAformer Illumina pool.}\label{stab:fer}\\
\toprule Dataset & receiver & collapse & \(c_{10\%}\) & coverage: failures/trials\\\midrule\endfirsthead
\toprule Dataset & receiver & collapse & \(c_{10\%}\) & coverage: failures/trials\\\midrule\endhead
\bottomrule\endfoot
""" + "\n".join(rows) + "\n\\end{longtable}}\n"
open(f'{L}/si_fer_v13.tex', 'w').write(t)
print('ok')
