"""v13 decoder outputs: Table 3, Fig. 6 and SI confirmation table, from
  * the exploratory adaptive runs v13/v13b (curves, first certified passing grid points; descriptive), and
  * the prespecified fixed-sample confirmation run v15 (n = 200 per point, fresh files, paired; inferential).
usage: python3 decoder_v13.py RESULTS_DIR CONFIRM_TRIALS LATEX_DIR"""
import json, sys, collections, numpy as np, matplotlib
from scipy.stats import beta, binom, binomtest
matplotlib.use('Agg'); import matplotlib.pyplot as plt
R, CT, L = sys.argv[1], sys.argv[2], sys.argv[3]
M = json.load(open(f'{R}/decoder_merged.json'))
S = {'v13': json.load(open(f'{R}/v13/summary.json')), 'v13b': json.load(open(f'{R}/v13b/summary.json')), 'v12': json.load(open(f'{R}/v12_summary.json'))}
CR = json.load(open(f'{R}/crossing.json'))
FLEN = {'song_0d': 1.0, 'dnaf_illu': 1.0, 'organick': 1.0, 'meiser_unaged': 0.92, 'dnaf_nano': 1.0, 'cnr': 1.0, 'chandak0': 1.0, 'antk_f1': 0.564, 'lietard_capped': 0.536}
LIM = {'song_0d': (3.2, 3.3), 'dnaf_illu': (2.7, 2.7), 'organick': (2.9, None), 'meiser_unaged': (2.7, None), 'dnaf_nano': (1.6, 1.7), 'cnr': (2.0, 2.3),
       'chandak0': (1.0, 1.6), 'antk_f1': (1.1, 3.6), 'lietard_capped': (1.2, 2.3)}
DS = [('song_0d', 'Song 0 d', 1.80), ('dnaf_illu', 'DNAformer Illumina', 1.80), ('organick', 'Organick id20\\(^\\ddagger\\)', 1.70),
      ('meiser_unaged', 'Meiser unaged\\(^\\ddagger\\)', 1.70), ('dnaf_nano', 'DNAformer nanopore', 1.44), ('cnr', 'Microsoft CNR', 1.44),
      ('chandak0', 'Chandak exp. 0', 0.96), ('antk_f1', 'Antkowiak File 1', 1.12), ('lietard_capped', 'Lietard capped', 1.12)]
def cp(k, n, a=0.01): return (0.0 if k == 0 else beta.ppf(a / 2, k, n - k + 1)), (1.0 if k == n else beta.ppf(1 - a / 2, k + 1, n - k))
def ul1(k, n, a=0.01): return 1.0 if k == n else beta.ppf(1 - a, k + 1, n - k)       # one-sided upper limit, fixed n
def ll1(k, n, a=0.01): return 0.0 if k == 0 else beta.ppf(a, k, n - k + 1)           # one-sided lower limit, fixed n
# ---- confirmation data
C = collections.defaultdict(dict)
for l in open(CT):
    r = json.loads(l)
    if r.get('ok') is None: continue
    C[(r['name'], r['method'], r['cov'])][r['seed']] = (not r['ok'], r['set'])
def conf(n, m, c):
    d = C.get((n, m, c), {}); k = sum(v[0] for v in d.values()); per = [sum(1 for v in d.values() if v[1] == s) for s in range(5)]
    pk = [sum(v[0] for v in d.values() if v[1] == s) for s in range(5)]
    return k, len(d), pk, per
NPASS = sum(1 for n, _, _ in DS for _ in (0, 1)) - 0   # pass claims: ours and best other per dataset (tie counted twice)
ALPHA_FW = 0.01 / 18
rows = []; srows = []; summ = {}
for n, lab, dens in DS:
    o = M[n]['turbo']['best']; others = [v['best'] for k, v in M[n].items() if k not in ('turbo', '_summary') and v.get('best', {}).get('reached')]
    bo = min(others, key=lambda b: b['thr']); mo = bo['method']
    co, ct = o['thr'], bo['thr']
    ko, no, pko, pno = conf(n, 'turbo', co); kt, nt, pkt, pnt = conf(n, mo, ct)
    kp, np_, pkp, pnp = conf(n, mo, co) if ct != co else (kt, nt, pkt, pnt)
    # paired comparison at c_ours: exact McNemar on discordant pairs
    do = C.get((n, 'turbo', co), {}); dt = C.get((n, mo, co), {})
    both = set(do) & set(dt); b10 = sum(1 for s in both if do[s][0] and not dt[s][0]); b01 = sum(1 for s in both if dt[s][0] and not do[s][0])
    pmc = binomtest(b10, b10 + b01, 0.5, alternative='less').pvalue if b10 + b01 else 1.0
    # grid bracket of the saving (monotone FER in coverage): ours crossing in (a_o, c_o], other in (a_t, c_t]
    Po = S[o['run']][f"{n}|turbo"]['points']; Pt = S[bo['run']][f"{n}|{mo}"]['points']
    a_o = max([p['cov'] for p in Po if p['cov'] < co and p['n'] >= 20 and cp(p['fails'], p['n'])[0] > 0.10] or [0])
    a_t = max([p['cov'] for p in Pt if p['cov'] < ct and p['n'] >= 20 and cp(p['fails'], p['n'])[0] > 0.10] or [0])
    if ct != co and np_ and ll1(kp, np_) > 0.10: a_t = max(a_t, co)
    s_lo = max(0.0, 1 - co / a_t) if a_t else 0.0; s_hi = 1 - a_o / ct
    passo = ul1(ko, no) < 0.10 if no else None; passt = ul1(kt, nt) < 0.10 if nt else None
    fwo = binom.cdf(ko, no, 0.10) < ALPHA_FW if no else None; fwt = binom.cdf(kt, nt, 0.10) < ALPHA_FW if nt else None
    mk = lambda ok, fw: ('' if ok else '\\(^\\ast\\)') + ('' if fw or not ok else '\\(^\\S\\)')
    cr = CR.get(n, {})
    lim = LIM[n]; f = FLEN[n]
    limtxt = f"{lim[0]*f:.1f} / " + (f"{lim[1]*f:.1f}" if lim[1] else '---')
    sav = 'tie' if co == ct else f"{round(100*(1-co/ct))}\\%"
    br = f"({100*s_lo:.0f}--{100*s_hi:.0f}\\%)"
    mname = 'Trellis BMA' if mo.startswith('tbma') else mo
    pair = '---' if co == ct else f"{kp}/{np_} (\\(p{'<' if pmc < 1e-4 else '='}{max(pmc,1e-4):.1g}\\))"
    rows.append(f"{lab} & {dens:.2f} & {co:g} & {ko}/{no}{mk(passo, fwo)} & {ct:g} & {kt}/{nt}{mk(passt, fwt)} & {pair} & "
                f"{cr.get('ours', float('nan')):.2f} / {cr.get('other', float('nan')):.2f} & {sav} {br} & {limtxt}\\\\")
    summ[n] = dict(c_ours=co, c_other=ct, other=mo, conf_ours=[ko, no], conf_other=[kt, nt], paired=[kp, np_], mcnemar_p=pmc,
                   b10=b10, b01=b01, pass_ours=passo, pass_other=passt, fw_ours=fwo, fw_other=fwt, saving=1 - co / ct,
                   bracket=[s_lo, s_hi], a_o=a_o, a_t=a_t, ul_ours=ul1(ko, no) if no else None, ul_other=ul1(kt, nt) if nt else None)
    for role, m, c, (k, nn, pk, pn) in (('this work', 'turbo', co, (ko, no, pko, pno)), (mname + ' at \\(c_{\\rm ours}\\)', mo, co, (kp, np_, pkp, pnp)),
                                        (mname, mo, ct, (kt, nt, pkt, pnt))):
        if role.endswith('{\\rm ours}\\)') and co == ct: continue
        srows.append(f"{lab if role == 'this work' else ''} & {role} & {c:g} & {k}/{nn} & {ul1(k, nn):.3f} & " + ' & '.join(f"{a}/{b}" for a, b in zip(pk, pn)) + '\\\\')
json.dump(summ, open(f'{R}/confirm_summary.json', 'w'), indent=1, default=lambda x: x.item() if hasattr(x, 'item') else str(x))
tab = r"""\begin{table}[!t]\centering\small
\caption{\textbf{Decoding files from real reads.} Nine of the seventeen datasets, one per technology and condition (choice in Methods). Coverage is in length-accepted reads per strand (the reads every receiver keeps; Supplementary Table~\ref{stab:ledger} converts to mapped reads). \(c_{\rm ours}\), \(c_{\rm other}\): first certified passing grid points of our receiver and of the best published method (Trellis BMA on every dataset, at its better read-collapsing setting) in the exploratory adaptive runs (quarter-read grid; descriptive, because their stopping rule does not have exact \(99\%\) coverage). Confirmation: a prespecified, fixed-sample run of \(200\) fresh files per point (new outer code, interleaver and message for every trial, one of five design sets, fresh read subsample), failures/trials; \(^\ast\): exact one-sided \(99\%\) upper limit not below \(10\%\); \(^\S\): passes at \(1\%\) but not after Bonferroni correction over the \(18\) pass claims. Paired: failures of the published method at \(c_{\rm ours}\) on the same files and reads as our receiver, with the exact one-sided McNemar \(p\)-value. Crossing: coverage at which a logistic fit in \(\log c\) to the exploratory curves reaches \(10\%\) (descriptive). Saving: \(1-c_{\rm ours}/c_{\rm other}\), with in parentheses the range of savings consistent with the grid (each receiver's \(10\%\) crossing lies between its last certified failing and its first certified passing coverage, assuming error rates fall with coverage). Limit: smallest coverage at which the pool-level upper and lower limits reach the density, converted to length-accepted reads. \(^\ddagger\)Designs without repeated bases: the density exceeds the ceiling \(\NoRepCeil\) of such designs, so these rows compare receivers on the same strands but are not achievable storage densities. All methods, including abPOA, Iterative reconstruction and DNAformer: Supplementary Table~\ref{stab:fer}.}\label{tab:decoder}
\setlength{\tabcolsep}{2.6pt}\begin{adjustbox}{max width=\textwidth}\begin{tabular}{lrcccccccc}\toprule
& & \multicolumn{2}{c}{this work} & \multicolumn{3}{c}{best published (Trellis BMA)} & & & \\\cmidrule(lr){3-4}\cmidrule(lr){5-7}
Dataset & density & \(c_{\rm ours}\) & confirmation & \(c_{\rm other}\) & confirmation & paired at \(c_{\rm ours}\) & crossing & saving (range) & limit (UB / LB)\\\midrule
""" + "\n".join(rows) + "\n\\bottomrule\\end{tabular}\\end{adjustbox}\\end{table}\n"
open(f'{L}/tab_decoder_nc.tex', 'w').write(tab)
stab = r"""\begin{table}[!htp]\centering\scriptsize
\caption{\textbf{Prespecified confirmation run.} Fixed \(n=200\) trials per point, chosen before the run from the exploratory thresholds; each trial is a fresh file (new outer code, interleaver and message, code seeds not used before) on design set \(t\bmod5\), with a fresh read subsample; at a given coverage both receivers decode the same files and reads. Failures/trials in total, exact one-sided \(99\%\) upper limit of the file error rate (valid for a fixed sample of independent files given the five design sets), and failures/trials on each design set. The design sets were drawn independently from the pool and may share designs (Methods); generalization is to new codes, messages and read samples on these designs, and the per-set counts show how much the five design sets differ.}\label{stab:confirm}
\setlength{\tabcolsep}{3pt}\begin{tabular}{llrrrccccc}\toprule
Dataset & receiver & \(c\) & failures & 99\% UL & set 0 & set 1 & set 2 & set 3 & set 4\\\midrule
""" + "\n".join(srows) + "\n\\bottomrule\\end{tabular}\\end{table}\n"
open(f'{L}/si_confirm.tex', 'w').write(stab)
# ---- figure: exploratory curves + confirmation points
plt.rcParams.update({'font.size': 7, 'axes.titlesize': 7.5, 'axes.labelsize': 7, 'xtick.labelsize': 6.5, 'ytick.labelsize': 6.5, 'legend.fontsize': 6,
                     'axes.grid': True, 'grid.color': '#e4e3df', 'grid.linewidth': 0.5, 'xtick.direction': 'in', 'ytick.direction': 'in', 'pdf.fonttype': 42, 'font.family': 'DejaVu Sans'})
FAMS = ['turbo', 'tbma', 'abpoa', 'iterative', 'dnaformer']
ST = {'turbo': ('this work', '#0b0b0b', 'o', '-'), 'tbma': ('Trellis BMA', '#2a78d6', 's', '-'), 'abpoa': ('abPOA', '#eb6834', '^', '--'),
      'iterative': ('Iterative reconstr.', '#1baf7a', 'v', ':'), 'dnaformer': ('DNAformer', '#8a4fbf', 'D', '-.')}
fig, axs = plt.subplots(3, 3, figsize=(7.08, 6.0))
for ax, (n, lab, dens) in zip(axs.ravel(), DS):
    for f in FAMS:
        if f not in M[n]: continue
        b = M[n][f]['best']; P = S[b['run']][f"{n}|{b['method']}"]['points']
        c = np.array([p['cov'] for p in P]); k = np.array([p['fails'] for p in P]); nn = np.array([p['n'] for p in P])
        fe = k / nn; ci = np.array([cp(a, bb) for a, bb in zip(k, nn)])
        l, col, mk_, ls = ST[f]
        ax.errorbar(c, fe, yerr=[fe - ci[:, 0], ci[:, 1] - fe], color=col, marker=mk_, ms=2.6, lw=0.9, ls=ls, capsize=1.2, elinewidth=0.5,
                    mfc=col if f == 'turbo' else 'white', label=l, alpha=0.85)
    s = summ[n]
    for (m, c, kn), col in ((('turbo', s['c_ours'], s['conf_ours']), '#0b0b0b'), ((s['other'], s['c_other'], s['conf_other']), '#2a78d6'), ((s['other'], s['c_ours'], s['paired']), '#2a78d6')):
        k, nn = kn
        if not nn: continue
        lo, hi = cp(k, nn)
        ax.errorbar([c], [k / nn], yerr=[[k / nn - lo], [hi - k / nn]], color=col, marker='*', ms=7, mfc='#f2c14e', mec=col, lw=0, elinewidth=0.9, capsize=2,
                    label='confirmation (n = 200)', zorder=5)
    ax.axhline(0.1, color='#9a9993', lw=0.7, ls=(0, (4, 2)))
    ax.set_title(f"{lab.split(chr(92))[0]}  ({dens:.2f} bits/nt)", loc='left'); ax.set_ylim(-0.03, 1.03)
for ax in axs[-1]: ax.set_xlabel('length-accepted reads per strand')
for ax in axs[:, 0]: ax.set_ylabel('file error rate')
H = {}
for ax in axs.ravel():
    for h, l in zip(*ax.get_legend_handles_labels()): H.setdefault(l, h)
fig.legend(list(H.values()), list(H.keys()), loc='upper center', ncol=6, bbox_to_anchor=(0.5, 1.025), frameon=False, fontsize=6.5)
fig.tight_layout(rect=(0, 0, 1, 0.975)); fig.savefig(f'{L}/figures/fig_decoder_fer.pdf', bbox_inches='tight'); fig.savefig(f'{L}/figures/fig_decoder_fer.png', dpi=300, bbox_inches='tight')
for n, s in summ.items(): print(n, s['conf_ours'], s['conf_other'], s['paired'], f"p={s['mcnemar_p']:.2g}", 'br', [round(x, 2) for x in s['bracket']], s['pass_ours'], s['pass_other'])
