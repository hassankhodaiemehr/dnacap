"""Figures for the NCS draft."""
import json, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pool import coverage_law
import sys,os
OUT = sys.argv[1]
COL = {'array': '#2a78d6', 'aged': '#eda100', 'photo': '#eb6834', 'nanopore': '#1baf7a'}
GLAB = {'array': 'Array synthesis, Illumina', 'aged': 'Aged DNA, Illumina', 'photo': 'Photolithographic, Illumina', 'nanopore': 'Nanopore'}
INK, INK2, GRID = '#0b0b0b', '#52514e', '#e4e3df'
plt.rcParams.update({'font.size': 8, 'axes.titlesize': 8, 'axes.labelsize': 8, 'xtick.labelsize': 7, 'ytick.labelsize': 7,
                     'legend.fontsize': 6.5, 'axes.edgecolor': '#3a3a38', 'axes.linewidth': 0.8, 'axes.labelcolor': INK,
                     'xtick.color': '#3a3a38', 'ytick.color': '#3a3a38', 'xtick.direction': 'in', 'ytick.direction': 'in',
                     'xtick.top': True, 'ytick.right': True, 'xtick.major.size': 3, 'ytick.major.size': 3,
                     'xtick.minor.size': 1.5, 'ytick.minor.size': 1.5, 'axes.spines.top': True, 'axes.spines.right': True,
                     'axes.grid': True, 'grid.color': GRID, 'grid.linewidth': 0.5, 'legend.frameon': True,
                     'legend.edgecolor': '#c3c2b7', 'legend.framealpha': 0.95, 'legend.fancybox': False,
                     'lines.linewidth': 1.4, 'font.family': 'DejaVu Sans', 'pdf.fonttype': 42, 'savefig.dpi': 600})
_savefig = plt.Figure.savefig
def _save_both(self, fname, *a, **k):
    _savefig(self, fname, *a, **k)
    if str(fname).endswith('.pdf'): _savefig(self, str(fname)[:-4] + '.png', *a, dpi=600, **{kk: v for kk, v in k.items() if kk != 'dpi'})
plt.Figure.savefig = _save_both
R = json.load(open('results_all.json'))
def ks(d): return sorted(int(k) for k in d)


import json
REF={n:json.load(open(f'air_ref_{n}.json'))[n] for n in ['organick','meiser_unaged']}
def fig_single():
    import os
    TH = json.load(open('theory_ds.json')) if os.path.exists('theory_ds.json') else {}
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(7.08, 4.0), gridspec_kw=dict(width_ratios=[1.45, 1], wspace=0.08), sharey=True)
    order = sorted([r for r in R if r['air1'] > 1.0], key=lambda r: r['air1'])
    for j, r in enumerate(order):
        c = COL[r['group']]
        ax.plot([r['thmG'], r['ub1']], [j, j], color=c, lw=5, alpha=0.25, solid_capstyle='butt',
                label='Theorem 1 bracket (positional model)' if j == 0 else None)
        t = TH.get(r['name'])
        if t:
            c1 = t['cert']['1'] if '1' in t['cert'] else t['cert'][1]
            ax.plot([c1['lo'], c1['hi']], [j + 0.24, j + 0.24], color=INK, lw=1.6, solid_capstyle='butt', label='certified rate, uniform input' if j == 0 else None)
            ax.plot(t['subcap'], j + 0.24, marker='|', ms=8, mew=1.6, color=INK, label='block cap $C_5/5$' if j == 0 else None)
        ax.plot(r['air1'], j, 'o', color=c, ms=4.5, mec='white', mew=0.7, label='measured AIR, one read' if j == 0 else None)
        if r['name'] in REF:
            d=REF[r['name']]; corr=d['air_uniform'][0]-d['air_empirical_markov'][0]
            ax.plot(r['air1']-corr, j, marker='*', color='#c0392b', ms=7, mec='white', mew=0.5)
        surv = r['thmG'] + r['Delta']
        ax2.barh(j, 2 - surv, color=c, alpha=0.45, height=0.62, label='deletions + substitutions' if j == 0 else None)
        ax2.barh(j, r['Delta'], left=2 - surv, color=c, height=0.62, hatch='////', edgecolor='white', lw=0, label='synchronization $\\Delta$' if j == 0 else None)
    ax.set_yticks(range(len(order))); ax.set_yticklabels([r['label'] for r in order], fontsize=6.3)
    ax.set_xlabel('bits per nucleotide (one read)'); ax.grid(axis='y', visible=False)
    ax.set_xlim(0.7, 2.0); ax.set_ylim(-0.7, len(order) - 0.3)
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D
    hs = [Line2D([], [], color='#8f8e88', lw=5, alpha=0.4), Line2D([], [], color=INK, lw=1.6),
          Line2D([], [], color=INK, marker='|', ms=8, mew=1.6, lw=0), Line2D([], [], color='#8f8e88', marker='o', ms=4.5, lw=0), Line2D([], [], color='#c0392b', marker='*', ms=7, lw=0)]
    ax.legend(hs, ['Theorem 1 bracket (positional model)', 'certified rate, uniform input (reference channel)', 'block cap $(qC_5+C_r)/N$ (reference channel)', 'measured AIR, one read (uniform reference)', 'measured AIR, actual no-repeat designs'],
              loc='upper center', bbox_to_anchor=(0.5, -0.11), ncol=3, fontsize=5.4, framealpha=1)
    ax2.set_xlabel('loss below 2 bits per nucleotide (lower bound)'); ax2.grid(axis='y', visible=False); ax2.set_xlim(0, 1.0)
    ax2.legend([Patch(fc='#8f8e88', alpha=0.45), Patch(fc='#8f8e88', hatch='////', ec='white')], ['deletions + substitutions', 'synchronization $\\Delta$'],
               loc='upper right', fontsize=5.6, framealpha=1)
    ax.set_title('a   single-read capacity', loc='left', fontsize=7.5, weight='bold')
    ax2.set_title('b   where the bits go', loc='left', fontsize=7.5, weight='bold')
    fig.savefig(OUT + 'fig_single.pdf', bbox_inches='tight'); plt.close(fig)

# ---- Fig 4: multi-read ----
def fig_multi():
    sel = [r for r in R if r['air_hard']]
    n = len(sel); cols = 4; rows = int(np.ceil(n / cols))
    fig, axs = plt.subplots(rows, cols, figsize=(7.08, 1.75 * rows), sharex=True)
    for ax, r in zip(axs.ravel(), sel):
        c = COL[r['group']]
        k = ks(r['ub']); ax.plot(k, [r['ub'][str(x)] if str(x) in r['ub'] else r['ub'][x] for x in k], color=INK2, lw=1.0, ls='--', label='upper bound')
        kh = ks(r['air_hard']); vh = np.maximum.accumulate([r['air_hard'][str(x)] if str(x) in r['air_hard'] else r['air_hard'][x] for x in kh])
        ax.plot(kh, vh, color=c, marker='o', ms=3, label='consensus AIR')
        if r['air_soft']:
            kss = ks(r['air_soft']); vs = np.maximum.accumulate([r['air_soft'][str(x)] if str(x) in r['air_soft'] else r['air_soft'][x] for x in kss])
            ax.plot(kss, vs, color=c, marker='s', ms=3.5, lw=0, mfc='white', label='joint soft AIR')
        if r['name'] in REF:
            ax.axhline(REF[r['name']]['H_markov_emp'], color='#c0392b', lw=0.9, ls=':')
            ax.text(1.05, REF[r['name']]['H_markov_emp']-0.035, 'design entropy', fontsize=5.5, color='#c0392b')
        ax.set_title(r['label'], fontsize=7.5); ax.set_xscale('log'); ax.set_ylim(min(1.3, vh[0] - 0.05), 2.02)
        ax.set_xticks([1, 2, 5, 10, 20]); ax.set_xticklabels(['1', '2', '5', '10', '20'])
    for ax in axs.ravel()[n:]: ax.axis('off')
    axs.ravel()[0].legend(fontsize=6, loc='lower right')
    for ax in axs[-1]: ax.set_xlabel('reads per strand $k$')
    fig.supylabel('bits per nucleotide', fontsize=8)
    fig.tight_layout(); fig.savefig(OUT + 'fig_multi.pdf', bbox_inches='tight'); plt.close(fig)

def fig_pool():
    A = json.load(open('audit.json')); D = json.load(open('design.json'))
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(7.08, 2.9), gridspec_kw=dict(width_ratios=[1.35, 1]))
    show = [('song_0d', 'array'), ('dnaf_illu', 'array'), ('song_28d', 'aged'), ('cnr', 'nanopore'), ('antk_f1', 'photo')]
    lab = {r['name']: r['label'] for r in R}
    for n, g in show:
        if n not in A['pool']: continue
        P = A['pool'][n]; cs = sorted(float(c) for c in P)
        lo = [P[str(c) if str(c) in P else str(int(c))]['lo'] for c in cs]; up = [P[str(c) if str(c) in P else str(int(c))]['up'] for c in cs]
        TC = json.load(open('trunc_corr.json'))
        if n not in TC:   # no tail correction computed: show only where the mass beyond 60 reads is negligible
            keep = [i for i, c in enumerate(cs) if c <= 20]; cs = [cs[i] for i in keep]; lo = [lo[i] for i in keep]; up = [up[i] for i in keep]
        if n in TC:   # restore coverage mass beyond 60 reads (v13, reassessment R11): upper +2P(K>60)-type correction, lower uses rate at 60
            tcs = [1, 10, 15, 20, 30, 50]
            lo = [l + float(np.interp(min(c, 50), tcs, [TC[n][str(x)]['lo'] for x in tcs])) for l, c in zip(lo, cs)]
            up = [min(2.0, u + float(np.interp(min(c, 50), tcs, [TC[n][str(x)]['up'] for x in tcs]))) for u, c in zip(up, cs)]
            lo = [min(l, u) for l, u in zip(lo, up)]
        ax.fill_between(cs, lo, up, color=COL[g], alpha=0.25, lw=0)
        ax.plot(cs, lo, color=COL[g], lw=1.2, ls='-' if n != 'dnaf_illu' else '--', label=lab[n])
    for a in A['audit']:
        if a['cov'] > 40: continue
        idx = (1 - 0.0) * np.log2(a['M']) / a['N']
        ax.plot(min(a['cov'], 60), a['R'] + idx, marker='D', ms=4, color=INK, mfc='white', mew=1)
        lbl = a['work'].replace('arXiv:2410.04886', 'Ding 2024').replace(' (File 1)', '')
        xy = (min(a['cov'], 60), a['R'] + idx)
        if a['work'].startswith('arXiv:2410.04886'):
            ty = 1.86 if 'scheme 1' in a['work'] else 1.95
            ax.annotate(lbl, xy, xytext=(1.06, ty), textcoords='data', fontsize=5.5, color=INK2, va='center',
                        arrowprops=dict(arrowstyle='-', color=INK2, lw=0.5, shrinkA=1, shrinkB=3))
        else:
            OFF = {'Song 2022': (-30, -9), 'Erlich 2017': (4, 3)}
            ax.annotate(lbl, xy, fontsize=5.5, color=INK2, xytext=OFF.get(a['work'], (4, -2)), textcoords='offset points')
    ax.set_xscale('log'); ax.set_xlim(1, 50); ax.set_ylim(0.3, 2.02)
    from matplotlib.ticker import FixedLocator, FixedFormatter, NullFormatter
    ax.xaxis.set_major_locator(FixedLocator([1, 2, 5, 10, 20, 50])); ax.xaxis.set_major_formatter(FixedFormatter(['1', '2', '5', '10', '20', '50'])); ax.xaxis.set_minor_formatter(NullFormatter())
    ax.set_xlabel('mean coverage (reads per strand)'); ax.set_ylabel('bits per nucleotide')
    ax.legend(fontsize=6, loc='lower right'); ax.set_title('a  pool-level limits (ordered clusters)', loc='left', fontsize=8)
    COL['rep'] = '#6250d6'
    for n, g in [('meiser_unaged', 'array'), ('meiser_repaired', 'rep'), ('meiser_aged', 'aged')]:
        for c, ls in [(3, ':'), (10, '-'), (30, '--')]:
            k = f'{n}_{c}'
            if k not in D: continue
            cur = np.array(D[k]['curve']); ax2.plot(cur[:, 0], cur[:, 1], color=COL[g], ls=ls, lw=1.1)
            ax2.plot(D[k]['Nstar'], D[k]['Rstar'], 'o', color=COL[g], ms=3)
    hs = [plt.Line2D([], [], color=COL[g]) for g in ['array', 'rep', 'aged']] + [plt.Line2D([], [], color=INK2, ls=l) for l in [':', '-', '--']]
    hs = [hs[0], hs[3], hs[1], hs[4], hs[2], hs[5]]
    ax2.legend(hs, ['unaged', '$c=3$', 'aged, repaired', '$c=10$', 'aged', '$c=30$'], fontsize=6, ncol=3, loc='upper center', columnspacing=1.0, handlelength=2.0, borderaxespad=0.3)
    ax2.set_xlabel('payload length $N$ (nt)'); ax2.set_ylabel('net bits per synthesized nt'); ax2.set_ylim(0, 2.1); ax2.set_yticks(np.arange(0, 1.81, 0.2))
    ax2.set_title('b  strand length under decay', loc='left', fontsize=8)
    fig.tight_layout(); fig.savefig(OUT + 'fig_pool.pdf', bbox_inches='tight'); plt.close(fig)


# ---- decoder demonstration ----
import glob
DEC_LABEL = {'meiser_unaged': 'Meiser unaged', 'song_0d': 'Song 0 d', 'organick': 'Organick id20', 'cnr': 'Microsoft CNR',
             'antk_f1': 'Antkowiak File 1', 'lietard_capped': 'Lietard capped', 'chandak0': 'Chandak exp. 0',
             'dnaf_nano': 'DNAformer nanopore', 'dnaf_illu': 'DNAformer Illumina'}
DEC_GROUP = {'meiser_unaged': 'array', 'song_0d': 'array', 'organick': 'array', 'cnr': 'nanopore', 'antk_f1': 'photo',
             'lietard_capped': 'photo', 'chandak0': 'nanopore', 'dnaf_nano': 'nanopore', 'dnaf_illu': 'array'}
if __name__ == '__main__':
    fig_single(); fig_multi(); fig_pool(); print('ok')
