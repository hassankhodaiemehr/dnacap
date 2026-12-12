"""Figures for the NCS draft."""
import json, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pool import coverage_law
OUT = './ncs/figures/'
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

# ---- Fig 2: positional error profiles ----
def fig_profiles():
    fig, axs = plt.subplots(1, 3, figsize=(7.08, 2.3), sharex=True)
    for r in R:
        x = np.linspace(0, 1, r['N'])
        for ax, key, lab in zip(axs, ['d', 's', 'g'], ['deletion', 'substitution', 'insertion']):
            v = np.asarray(r['pos'][key][:r['N']])
            ax.plot(x, v, color=COL[r['group']], lw=1.0, alpha=0.85)
            ax.set_title(lab + ' probability', fontsize=8, color=INK)
    for ax in axs: ax.set_yscale('log'); ax.set_xlabel('relative position in payload'); ax.set_ylim(3e-5, 0.3)
    hs = [plt.Line2D([], [], color=COL[g], lw=1.6) for g in COL]
    fig.legend(hs, [GLAB[g] for g in COL], loc='lower center', ncol=4, bbox_to_anchor=(0.5, -0.06))
    fig.tight_layout(rect=(0, 0.08, 1, 1)); fig.savefig(OUT + 'fig_profiles.pdf', bbox_inches='tight'); plt.close(fig)

# ---- Fig 3: single-read brackets ----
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
        surv = r['thmG'] + r['Delta']
        ax2.barh(j, 2 - surv, color=c, alpha=0.45, height=0.62, label='deletions + substitutions' if j == 0 else None)
        ax2.barh(j, r['Delta'], left=2 - surv, color=c, height=0.62, hatch='////', edgecolor='white', lw=0, label='synchronization $\\Delta$' if j == 0 else None)
    ax.set_yticks(range(len(order))); ax.set_yticklabels([r['label'] for r in order], fontsize=6.3)
    ax.set_xlabel('bits per nucleotide (one read)'); ax.grid(axis='y', visible=False)
    ax.set_xlim(0.7, 2.0); ax.set_ylim(-0.7, len(order) - 0.3)
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D
    hs = [Line2D([], [], color='#8f8e88', lw=5, alpha=0.4), Line2D([], [], color=INK, lw=1.6),
          Line2D([], [], color=INK, marker='|', ms=8, mew=1.6, lw=0), Line2D([], [], color='#8f8e88', marker='o', ms=4.5, lw=0)]
    ax.legend(hs, ['Theorem 1 bracket (positional model)', 'certified rate, uniform input', 'block cap $C_5/5$', 'measured AIR, one read'],
              loc='upper left', fontsize=5.4, framealpha=1)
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
    show = [('song_0d', 'array'), ('organick', 'array'), ('meiser_aged', 'aged'), ('cnr', 'nanopore'), ('antk_f1', 'photo')]
    lab = {r['name']: r['label'] for r in R}
    for n, g in show:
        if n not in A['pool']: continue
        P = A['pool'][n]; cs = sorted(float(c) for c in P)
        lo = [P[str(c) if str(c) in P else str(int(c))]['lo'] for c in cs]; up = [P[str(c) if str(c) in P else str(int(c))]['up'] for c in cs]
        ax.fill_between(cs, lo, up, color=COL[g], alpha=0.25, lw=0)
        ax.plot(cs, lo, color=COL[g], lw=1.2, ls='-' if n != 'organick' else '--', label=lab[n])
    for a in A['audit']:
        if a['cov'] > 40: continue
        idx = (1 - 0.0) * np.log2(a['M']) / a['N']
        ax.plot(min(a['cov'], 60), a['R'] + idx, marker='D', ms=4, color=INK, mfc='white', mew=1)
        OFF = {'Song 2022': (-30, -9), 'Erlich 2017': (4, 3), 'arXiv:2410.04886 (scheme 1)': (-62, 2), 'arXiv:2410.04886 (scheme 2)': (4, 2)}
        ax.annotate(a['work'].replace('arXiv:2410.04886', 'Ding 2024').replace(' (File 1)', ''), (min(a['cov'], 60), a['R'] + idx),
                    fontsize=5.5, color=INK2, xytext=OFF.get(a['work'], (4, -2)), textcoords='offset points')
    ax.set_xscale('log'); ax.set_xlim(1, 50); ax.set_ylim(0.3, 2.02)
    ax.set_xlabel('mean coverage (reads per strand)'); ax.set_ylabel('bits per nucleotide')
    ax.legend(fontsize=6, loc='lower right'); ax.set_title('a  pool-level capacity', loc='left', fontsize=8)
    COL['rep'] = '#6250d6'
    for n, g in [('meiser_unaged', 'array'), ('meiser_repaired', 'rep'), ('meiser_aged', 'aged')]:
        for c, ls in [(3, ':'), (10, '-'), (30, '--')]:
            k = f'{n}_{c}'
            if k not in D: continue
            cur = np.array(D[k]['curve']); ax2.plot(cur[:, 0], cur[:, 1], color=COL[g], ls=ls, lw=1.1)
            ax2.plot(D[k]['Nstar'], D[k]['Rstar'], 'o', color=COL[g], ms=3)
    hs = [plt.Line2D([], [], color=COL[g]) for g in ['array', 'rep', 'aged']] + [plt.Line2D([], [], color=INK2, ls=l) for l in [':', '-', '--']]
    ax2.legend(hs, ['unaged', 'aged, repaired', 'aged', '$c=3$', '$c=10$', '$c=30$'], fontsize=6, ncol=2, loc='lower right')
    ax2.set_xlabel('payload length $N$ (nt)'); ax2.set_ylabel('net bits per synthesized nt'); ax2.set_ylim(0, 1.8)
    ax2.set_title('b  strand length under decay', loc='left', fontsize=8)
    fig.tight_layout(); fig.savefig(OUT + 'fig_pool.pdf', bbox_inches='tight'); plt.close(fig)

if __name__ == '__main__':
    fig_profiles(); fig_single(); fig_multi(); fig_pool(); print('ok')

# ---- decoder demonstration ----
import glob
DEC_LABEL = {'meiser_unaged': 'Meiser unaged', 'song_0d': 'Song 0 d', 'organick': 'Organick id20', 'cnr': 'Microsoft CNR',
             'antk_f1': 'Antkowiak File 1', 'lietard_capped': 'Lietard capped', 'chandak0': 'Chandak exp. 0',
             'dnaf_nano': 'DNAformer nanopore', 'dnaf_illu': 'DNAformer Illumina'}
DEC_GROUP = {'meiser_unaged': 'array', 'song_0d': 'array', 'organick': 'array', 'cnr': 'nanopore', 'antk_f1': 'photo',
             'lietard_capped': 'photo', 'chandak0': 'nanopore', 'dnaf_nano': 'nanopore', 'dnaf_illu': 'array'}
def load_dec():
    rows = []
    for f in sorted(glob.glob('dec_*.json')):
        d = json.load(open(f)); d['clus'] = f.endswith('_clus.json'); d['file'] = f; rows.append(d)
    return rows

def fig_decoder():
    rows = [d for d in load_dec() if not d['clus'] and d['name'] in DEC_LABEL]
    best = {}
    for d in rows: best[d['name']] = d
    rows = [best[k] for k in DEC_LABEL if k in best]
    meths = [('cons_hard', 'consensus, hard', '#c3c2b7'), ('cons_soft', 'consensus, soft', '#8f8e88'),
             ('soft', 'per-read soft', '#8fbbeb'), ('turbo', 'per-read soft + iterative', '#2a78d6')]
    fig = plt.figure(figsize=(7.08, 6.8))
    gs = fig.add_gridspec(2, 3, height_ratios=[2.2, 1], hspace=0.3, wspace=0.28)
    ax = fig.add_subplot(gs[0, :])
    h = 0.19
    for j, d in enumerate(rows):
        for m_i, (m, lab, col) in enumerate(meths):
            v = d['methods'].get(m, {}).get('cmin')
            y = j + (m_i - 1.5) * h
            if v is None:
                tried = max([float(c) for c in d['methods'].get(m, {}).get('trials', {'0': 0}).keys()] + [0])
                ax.barh(y, tried, height=h * 0.9, color='white', edgecolor=col, hatch='////', lw=0.8)
                ax.text(tried + 0.3, y, f'fails up to {tried:g}', va='center', fontsize=5.2, color=INK2)
            else:
                ax.barh(y, v, height=h * 0.9, color=col, label=lab if j == 0 else None)
                ax.text(v + 0.3, y, f'{v:g}', va='center', fontsize=5.0, color=INK)
    ax.set_yticks(range(len(rows))); ax.set_yticklabels([f"{DEC_LABEL[d['name']]}  ({d['density']:.2f} bits/nt)" for d in rows], fontsize=6.2)
    ax.invert_yaxis(); ax.set_xlabel('mean reads per strand needed to recover the file'); ax.grid(axis='y', visible=False)
    ax.set_xlim(0, 56); ax.legend(fontsize=6, loc='lower right', ncol=2, framealpha=1)
    ax.set_title('a   coverage needed to decode', loc='left', fontsize=7.5, weight='bold')
    for p_i, (name, ttl) in enumerate([('meiser_unaged', 'b   array (Meiser)'), ('cnr', 'c   nanopore (CNR)'), ('antk_f1', 'd   photolithographic (Antkowiak)')]):
        axp = fig.add_subplot(gs[1, p_i]); d = best[name]
        pil = d.get('pilot_every') or 0; Nd = d['N'] - (len(range(pil // 2, d['N'], pil)) if pil else 0)
        K = round(d['rate'] * 2 * Nd * d['S'])
        for m, lab, col in meths:
            tr = d['methods'].get(m, {}).get('trials', {})
            if not tr: continue
            cs = sorted(float(c) for c in tr)
            ber = [max(np.mean([t[1] for t in tr[str(c) if str(c) in tr else (str(int(c)) if str(int(c)) in tr else c)]]) / K, 1e-6) for c in cs]
            axp.plot(cs, ber, color=col, marker='o', ms=2.5, lw=1.2)
        axp.set_yscale('log'); axp.set_ylim(8e-7, 0.5); axp.set_xscale('log'); axp.set_xlim(1, 30)
        axp.set_xticks([1, 2, 5, 10, 20]); axp.set_xticklabels(['1', '2', '5', '10', '20'])
        axp.set_xlabel('reads per strand'); axp.set_title(ttl, loc='left', fontsize=7, weight='bold')
        axp.axhspan(8e-7, 1.5e-6, color='#eaf7f1', lw=0); axp.text(1.1, 1.05e-6, 'file recovered', fontsize=5, color='#008300', va='center')
        if p_i == 0: axp.set_ylabel('information bits in error')
    fig.savefig(OUT + 'fig_decoder.pdf', bbox_inches='tight'); plt.close(fig)

def fig_cost():
    C = json.load(open('cost.json'))
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(7.08, 2.6))
    show = [('song_0d', 'array'), ('cnr', 'nanopore'), ('antk_f1', 'photo')]
    lab = {r['name']: r['label'] for r in R}
    for n, g in show:
        if n not in C: continue
        for key, ls in (('consensus', '--'), ('joint', '-')):
            rows = C[n][key]; rho = [r['rho'] for r in rows]
            ax.plot(rho, [r['cstar'] for r in rows], color=COL[g], ls=ls, lw=1.2, label=f"{lab[n]} ({key})" if key == 'joint' else None)
            ax2.plot(rho, [r['cost'] for r in rows], color=COL[g], ls=ls, lw=1.2)
    for a in (ax, ax2):
        a.set_xscale('log'); a.set_xlabel(r'read/write cost ratio $\rho = T\,q/s$')
        a.axvspan(5e-7, 1e-4, color='#e4e3df', alpha=0.6, lw=0)
    ax.set_yscale('log'); ax.set_ylabel('cost-optimal coverage $c^*$'); ax.legend(fontsize=6); ax.yaxis.set_major_formatter(matplotlib.ticker.ScalarFormatter()); ax.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); ax.set_yticks([2, 5, 10, 20, 50])
    ax2.set_ylabel('synthesized nt per stored bit'); ax2.set_ylim(0.5, 3.5)
    ax.set_title('a', loc='left', fontsize=8); ax2.set_title('b  (dashed: consensus, solid: joint)', loc='left', fontsize=8)
    fig.tight_layout(); fig.savefig(OUT + 'fig_cost.pdf', bbox_inches='tight'); plt.close(fig)

def fig_schematic():
    from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
    fig, ax = plt.subplots(figsize=(7.08, 3.0)); ax.set_xlim(0, 100); ax.set_ylim(0, 44); ax.axis('off')
    def box(x, y, w, h, title, body, col):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0.3,rounding_size=1.0', fc=col, ec='#3a3a38', lw=0.8))
        ax.text(x + w / 2, y + h - 1.6, title, ha='center', va='top', fontsize=6.8, weight='bold', color=INK)
        ax.text(x + w / 2, y + h - 5.6, body, ha='center', va='top', fontsize=5.6, color=INK2, linespacing=1.3)
    def arr(x1, y1, x2, y2):
        ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle='-|>', mutation_scale=7, lw=0.8, color='#3a3a38', shrinkA=0, shrinkB=0))
    W = 17.5
    box(0.5, 13, W, 29, 'Public data', '17 datasets\n8 studies\n6.2 million reads\n\narray, photolitho-\ngraphic, aged DNA\nIllumina, nanopore', '#eef4fc')
    box(20.6, 13, W, 29, 'Reads to strands', 'adapter trimming\nread merging\nmapping, or design-\nfree clustering\npayload extraction', '#eef4fc')
    box(40.7, 28, W, 14, 'Channel model', 'EM on alignment\nlattices; positional\nIDS channel', '#fdf1e9')
    box(40.7, 9, W, 15.5, 'Pool statistics', 'abundance, dropouts\nshared errors\nfragment survival', '#fdf1e9')
    box(60.8, 30, W, 12, 'Theory', 'bounds, uniqueness,\ncertified rates', '#eaf7f1')
    box(60.8, 15.5, W, 12, 'Measured AIRs', 'single, consensus,\njoint soft reads', '#eaf7f1')
    box(60.8, 1, W, 12, 'Decoder', 'IRA code + per-read\nsoft detection', '#eaf7f1')
    box(81.5, 9, W, 33, 'Outputs', 'capacity vs\ncoverage\n\naudit of\npublished systems\n\nreads needed to\ndecode a file\n\ncost per bit,\nstrand design', '#f6f0fc')
    arr(18.3, 27.5, 20.3, 27.5)
    arr(38.4, 35, 40.4, 35); arr(38.4, 17, 40.4, 17)
    arr(58.5, 36, 60.5, 36); arr(58.5, 33, 60.5, 22); arr(58.5, 31, 60.5, 7)
    arr(78.6, 36, 81.2, 36); arr(78.6, 21.5, 81.2, 24); arr(78.6, 7, 81.2, 11)
    arr(58.5, 13, 81.2, 13.5)
    fig.savefig(OUT + 'fig_schematic.pdf', bbox_inches='tight'); plt.close(fig)

def fig_robust():
    import glob, os
    import audit as AU
    fig, axs = plt.subplots(1, 3, figsize=(7.08, 2.6), gridspec_kw=dict(width_ratios=[1.3, 1, 1.1], wspace=0.45))
    ax = axs[0]
    rows = [(r['label'], r['group'], json.load(open(f"shared_{r['name']}.json"))['rho']) for r in R if os.path.exists(f"shared_{r['name']}.json")]
    rows.sort(key=lambda t: t[2])
    ax.barh(range(len(rows)), [100 * max(t[2], 0) for t in rows], color=[COL[t[1]] for t in rows], height=0.65)
    ax.set_yticks(range(len(rows))); ax.set_yticklabels([t[0] for t in rows], fontsize=5.4); ax.set_xscale('symlog', linthresh=1); ax.set_xlim(0, 80)
    ax.set_xlabel('excess shared errors (%)'); ax.grid(axis='y', visible=False)
    ax.set_title('a   errors shared between reads', loc='left', fontsize=7, weight='bold')
    ax = axs[1]
    pairs = [('Meiser', 'dec_meiser_unaged_0.85_p0.json', 'dec_meiser_unaged_0.85_p0_clus.json'),
             ('Antkowiak', 'dec_antk_f1_0.7_p5.json', 'dec_antk_f1_0.7_p5_clus.json')]
    for k, (lab, f1, f2) in enumerate(pairs):
        d1, d2 = json.load(open(f1)), json.load(open(f2))
        for m_i, (m, col) in enumerate((('turbo', '#2a78d6'), ('cons_hard', '#c3c2b7'))):
            for c_i, d in enumerate((d1, d2)):
                v = d['methods'][m]['cmin']; x = k * 2.6 + m_i * 1.15 + c_i * 0.5
                if v is None:
                    v = max(float(c) for c in d['methods'][m]['trials']); ax.bar(x, v, width=0.45, color='white', edgecolor=col, hatch='////')
                else:
                    ax.bar(x, v, width=0.45, color=col, alpha=1.0 if c_i == 0 else 0.55, edgecolor=col)
    ax.set_xticks([0.25, 1.4, 2.85, 4.0]); ax.set_xticklabels(['iterative', 'hard cons.', 'iterative', 'hard cons.'], fontsize=5.4, rotation=25)
    ax.text(0.8, 15.2, 'Meiser', ha='center', fontsize=6); ax.text(3.4, 15.2, 'Antkowiak', ha='center', fontsize=6)
    ax.set_ylim(0, 16.5); ax.set_ylabel('reads per strand to decode'); ax.grid(axis='x', visible=False)
    ax.set_title('b   imperfect clustering', loc='left', fontsize=7, weight='bold')
    ax = axs[2]
    for n, lab in (('song_0d', 'Song 0 d'), ('meiser_unaged', 'Meiser unaged'), ('cnr', 'Microsoft CNR'), ('antk_f1', 'Antkowiak F1'), ('meiser_aged', 'Meiser aged')):
        w = AU.abundance(n); w = np.sort(w / w.mean())
        g = next(r['group'] for r in R if r['name'] == n)
        ax.plot(w, np.arange(1, len(w) + 1) / len(w), color=COL[g], lw=1.2, ls='--' if n == 'meiser_aged' else '-', label=lab)
    ax.set_xscale('log'); ax.set_xlim(0.05, 10); ax.set_xlabel('relative abundance'); ax.set_ylabel('fraction of strands')
    ax.legend(fontsize=5.2, loc='lower right')
    ax.set_title('c   coverage bias', loc='left', fontsize=7, weight='bold')
    fig.savefig(OUT + 'figS_robust.pdf', bbox_inches='tight'); plt.close(fig)

def fig_scaling():
    B = json.load(open('bench.json'))
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(7.08, 2.6), gridspec_kw=dict(wspace=0.3))
    for name, ls in (('array', '-'), ('nanopore', '--')):
        rows = B[name]
        for key, lab, col in (('q1', '1 read', '#2a78d6'), ('q2', '2 reads', '#eb6834'), ('q3', '3 reads', '#b3261e')):
            xs = [r['N'] for r in rows if key in r]; ys = [r[key] for r in rows if key in r]
            ax.plot(xs, ys, color=col, ls=ls, marker='o', ms=3, label=f'{lab}' if name == 'array' else None)
    ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlabel('strand length $N$'); ax.set_ylabel('seconds per strand (one core)')
    ax.axhline(1e6 / 1e6, color=GRID)
    ax.legend(fontsize=6, title='joint likelihood of', title_fontsize=6, loc='upper left')
    ax.text(0.98, 0.04, 'solid: array rates\ndashed: nanopore rates', transform=ax.transAxes, ha='right', fontsize=5.3, color=INK2)
    ax.set_title('a   cost of joint reads', loc='left', fontsize=7, weight='bold')
    ba = B['ba']; n = [b['n'] for b in ba]
    ax2.plot(n, [b['outputs'] for b in ba], color='#6250d6', marker='s', ms=3, label='outputs')
    ax2.plot(n, [b['inputs'] for b in ba], color='#1baf7a', marker='^', ms=3, label='inputs')
    ax2.plot(n, [b['orbits'] for b in ba], color='#1baf7a', marker='v', ms=3, ls='--', label='input orbits')
    ax2.plot([5, 6, 7], [ba[-1]['outputs'], (4 ** 13 - 1) // 3, (4 ** 15 - 1) // 3], color='#6250d6', ls=':', lw=1)
    ax2.set_yscale('log'); ax2.set_xlabel('block length $n$'); ax2.set_ylabel('count')
    ax3 = ax2.twinx(); ax3.plot(n, [b['seconds'] for b in ba], color=INK, marker='o', ms=3, lw=1.0)
    ax3.annotate('run time', (4.6, ba[-1]['seconds'] * 0.6), fontsize=5.5, color=INK, ha='right'); ax3.set_yscale('log'); ax3.set_ylabel('seconds (exact $C_n$)')
    ax3.grid(False)
    ax2.legend(fontsize=6, loc='upper left')
    ax2.set_title('b   cost of exact capacity', loc='left', fontsize=7, weight='bold')
    fig.savefig(OUT + 'figS_scaling.pdf', bbox_inches='tight'); plt.close(fig)
