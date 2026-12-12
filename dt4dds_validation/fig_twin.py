"""Figures for the digital-twin test (NAR version): fig_twin.pdf (prospective test, chemistries A-D) and
fig_knobs.pdf (process settings and predicted-vs-observed). Inputs: predictions_*.json, results/summary.json."""
import json, sys, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
OUT = sys.argv[1] if len(sys.argv) > 1 else 'figures/'
INK, INK2, GRID = '#0b0b0b', '#52514e', '#e4e3df'
C_OURS, C_TB, C_PRED, C_FLOOR = '#2a78d6', '#c2185b', '#9fc3ea', '#52514e'
plt.rcParams.update({'font.size': 8, 'axes.titlesize': 8, 'axes.labelsize': 8, 'xtick.labelsize': 7, 'ytick.labelsize': 7,
                     'legend.fontsize': 6.5, 'axes.edgecolor': '#3a3a38', 'axes.linewidth': 0.8, 'xtick.direction': 'in',
                     'ytick.direction': 'in', 'axes.grid': True, 'grid.color': GRID, 'grid.linewidth': 0.5,
                     'legend.edgecolor': '#c3c2b7', 'legend.fancybox': False, 'lines.linewidth': 1.3,
                     'font.family': 'DejaVu Sans', 'pdf.fonttype': 42, 'savefig.dpi': 600})
S = json.load(open('results/summary.json'))
P = {k: json.load(open(f'predictions_{k}.json')) for k in S}
LAB = {'A': 'Twist synthesis', 'B': 'Electrochemical synthesis', 'C': 'Photolithographic synthesis',
       'D': 'Twist synthesis, aged 2 half-lives'}

def obs(k, who):
    o = S[k]['observed']; c = o['ours_c10' if who == 'ours' else 'tbma_c10']; ci = o['ours_ci' if who == 'ours' else 'tbma_ci']
    return c, (ci if ci else [c, c])

def curve(k, meth):
    cur = S[k]['curves'][meth]['points']; c = np.array([p['cov'] for p in cur])
    fer = np.array([p['fer'] for p in cur]); lo = np.array([p['ci'][0] for p in cur]); hi = np.array([p['ci'][1] for p in cur])
    return c, fer, lo, hi

def tbm(k): return S[k]['observed']['tbma_setting']

# ---------------- Figure: prospective test ----------------
fig = plt.figure(figsize=(7.08, 5.6))
gs = fig.add_gridspec(3, 4, height_ratios=[0.62, 1.0, 1.0], hspace=0.62, wspace=0.48)
axs = fig.add_subplot(gs[0, :]); axs.axis('off'); axs.set_xlim(0, 100); axs.set_ylim(-3, 22)
boxes = [(1, 'calibration\npool', '#eef4fb'), (17, 'fit model,\nmeasure rates', '#eef4fb'),
         (33, 'freeze\npredictions', '#fdf1d8'), (52, 'encode a\nnew file', '#eef4fb'),
         (68, 'digital twin:\nsynthesis to\nsequencing', '#eef4fb'), (84, 'cluster by\nindex, decode', '#eef4fb')]
for x, t, fc in boxes:
    axs.add_patch(FancyBboxPatch((x, 3), 14.5, 15, boxstyle='round,pad=0.4,rounding_size=1.2', fc=fc, ec='#8f8e88', lw=0.7))
    axs.text(x + 7.25, 10.5, t, ha='center', va='center', fontsize=6.6, color=INK)
for x0, x1 in [(16.0, 16.9), (32.0, 32.9), (48.0, 51.9), (67.0, 67.9), (83.0, 83.9)]:
    axs.annotate('', xy=(x1, 10.5), xytext=(x0, 10.5), arrowprops=dict(arrowstyle='-|>', color=INK2, lw=0.9))
axs.text(0, 21.5, 'a', fontsize=9, weight='bold', va='top')
axs.text(49.8, -1.6, 'decoding starts only after the predictions are frozen', ha='center', fontsize=6, color=INK2, style='italic')

ax = fig.add_subplot(gs[1, :2]); ks = ['A', 'D', 'B', 'C']
for j, k in enumerate(ks):
    p = P[k]; band = p['P3_c10_interval']
    ax.add_patch(plt.Rectangle((band[0], j - 0.3), band[1] - band[0], 0.6, color=C_PRED, alpha=0.55, lw=0,
                               label='pre-registered band' if j == 0 else None))
    ax.plot([p['P2_c_UB']] * 2, [j - 0.38, j + 0.38], color=C_FLOOR, lw=1.6, label='predicted floor' if j == 0 else None)
    for who, col, mk, dy in [('ours', C_OURS, 'o', -0.13), ('tbma', C_TB, 's', 0.13)]:
        c, ci = obs(k, who)
        ax.errorbar(c, j + dy, xerr=[[c - ci[0]], [ci[1] - c]], fmt=mk, color=col, ms=4, mec='white', mew=0.5, capsize=1.5,
                    lw=0.9, label=('this work' if who == 'ours' else 'Trellis BMA') if j == 0 else None)
ax.set_yticks(range(len(ks))); ax.set_yticklabels([f"{LAB[k]}\n{P[k]['density']:.2f} bits/nt" for k in ks], fontsize=6.2)
ax.set_xscale('log'); ax.set_xticks([1, 2, 3, 5, 8]); ax.set_xticklabels(['1', '2', '3', '5', '8']); ax.set_xlim(0.9, 10.5)
ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); ax.set_ylim(len(ks) - 0.5, -0.5); ax.grid(axis='y', visible=False)
ax.set_xlabel('reads per strand at 10% file error')
ax.set_title('b', loc='left', weight='bold', fontsize=9)

pos = [(1, 2), (1, 3), (2, 0), (2, 1)]
for (r, cidx), k, letter in zip(pos, ks, 'cdef'):
    ax = fig.add_subplot(gs[r, cidx]); p = P[k]
    ax.axvspan(*p['P3_c10_interval'], color=C_PRED, alpha=0.45, lw=0)
    ax.axvline(p['P2_c_UB'], color=C_FLOOR, lw=1.2)
    for meth, col, mk in [('turbo', C_OURS, 'o'), (tbm(k), C_TB, 's')]:
        c, fer, lo, hi = curve(k, meth)
        z = fer == 0
        ax.plot(c, np.where(z, 1.2e-2, fer), color=col, lw=1.1)
        ax.plot(c[~z], fer[~z], color=col, marker=mk, ms=2.8, ls='none')
        ax.plot(c[z], np.full(z.sum(), 1.2e-2), color=col, marker=mk, ms=2.8, ls='none', mfc='white')
    ax.axhline(0.1, color=INK2, ls='--', lw=0.7)
    ax.set_yscale('log'); ax.set_ylim(8e-3, 1.3); ax.set_title(f'{letter}   {LAB[k].split(",")[0]}' + (', aged' if k == 'D' else ''), loc='left', fontsize=7)
    ax.set_xlabel('reads per strand', fontsize=7)
    if cidx in (0, 2): ax.set_ylabel('file error rate', fontsize=7, labelpad=1)
ax2 = fig.add_subplot(gs[2, 2:]); ax2.axis('off')
lines = [plt.Line2D([], [], color=C_OURS, marker='o', ms=3, lw=1.1), plt.Line2D([], [], color=C_TB, marker='s', ms=3, lw=1.1),
         plt.Rectangle((0, 0), 1, 1, color=C_PRED, alpha=0.5), plt.Line2D([], [], color=C_FLOOR, lw=1.2),
         plt.Line2D([], [], color=INK2, ls='--', lw=0.7)]
ax2.legend(lines, ['this work (iterative soft receiver)', 'Trellis BMA (same channel model, same pilots)',
                   'pre-registered band for this work', 'predicted floor (no receiver below)', '10% file error\n(open markers: no failure in 40 files)'],
           loc='center', fontsize=6.5, frameon=False)
fig.savefig(OUT + 'fig_twin.pdf', bbox_inches='tight'); fig.savefig(OUT + 'fig_twin.png', bbox_inches='tight', dpi=300)
plt.close(fig)

# ---------------- Figure: process settings ----------------
fig, axs = plt.subplots(1, 4, figsize=(7.08, 2.45), gridspec_kw=dict(wspace=0.45))
series = [('synthesis coverage spread $\\sigma$', [('Asig015', 0.15), ('A', 0.30), ('Asig06', 0.6), ('Asig10', 1.0)], 'a'),
          ('PCR cycles (Taq)', [('Acyc5', 5), ('Acyc15', 15), ('Acyc25', 25), ('Acyc35', 35)], 'b'),
          ('ageing (half-lives)', [('A', 0), ('Aage1', 1), ('Aage3', 3)], 'c')]
for ax, (xl, pts, letter) in zip(axs[:3], series):
    x = np.array([v for _, v in pts])
    for who, col, mk in [('ours', C_OURS, 'o'), ('tbma', C_TB, 's')]:
        y = np.array([obs(k, who)[0] for k, _ in pts]); e = np.array([obs(k, who)[1] for k, _ in pts]).T
        ax.errorbar(x, y, yerr=[y - e[0], e[1] - y], color=col, marker=mk, ms=3.5, mec='white', mew=0.4, capsize=1.5, lw=1.0,
                    label='this work' if who == 'ours' else 'Trellis BMA')
    ax.plot(x, [P[k]['P2_c_LB'] for k, _ in pts], color=INK2, ls=':', lw=1.0, marker='^', ms=2.5, label='predicted, measured rates')
    ax.plot(x, [P[k]['P2_c_UB'] for k, _ in pts], color=C_FLOOR, lw=1.0, label='predicted floor')
    ax.set_xlabel(xl, fontsize=7); ax.set_title(letter, loc='left', weight='bold', fontsize=9)
    if letter == 'a': ax.set_ylabel('reads per strand at 10% file error', fontsize=7)
    if letter == 'b': ax.set_ylim(2.5, 3.5)
    if letter == 'c': ax.set_ylim(2.5, 4.5)
ax = axs[3]
GR = {'A': '#2a78d6', 'B': '#1baf7a', 'C': '#eb6834', 'D': '#eda100'}
for k in S:
    c, ci = obs(k, 'ours'); col = GR.get(k, '#2a78d6')
    ax.errorbar(P[k]['P2_c_LB'], c, yerr=[[c - ci[0]], [ci[1] - c]], fmt='o', color=col, ms=3.2, mec='white', mew=0.4, capsize=1.2, lw=0.8)
lim = [1.8, 10]; ax.plot(lim, lim, color=INK2, lw=0.8)
ax.plot(lim, [1.13 * v for v in lim], color=INK2, lw=0.8, ls='--')
ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlim(*lim); ax.set_ylim(1.8, 30)
for a in (ax.xaxis, ax.yaxis):
    a.set_major_locator(matplotlib.ticker.FixedLocator([2, 3, 5, 8])); a.set_major_formatter(matplotlib.ticker.FixedFormatter(['2', '3', '5', '8']))
    a.set_minor_formatter(matplotlib.ticker.NullFormatter())
ax.set_xlabel('predicted from measured rates', fontsize=7); ax.set_ylabel('observed, this work', fontsize=7)
ax.set_title('d', loc='left', weight='bold', fontsize=9)

hs = [plt.Line2D([], [], color=v, marker='o', ls='none', ms=3) for v in GR.values()] + [plt.Line2D([], [], color=INK2, lw=0.8), plt.Line2D([], [], color=INK2, lw=0.8, ls='--')]
ax.legend(hs, ['Twist settings', 'electrochemical', 'photolithographic', 'aged (1.70 bits/nt)', 'y = x', 'y = 1.13 x'], fontsize=5, loc='upper left', framealpha=1)
h0, l0 = axs[0].get_legend_handles_labels()
fig.legend(h0, l0, loc='lower center', ncol=4, fontsize=6.3, frameon=False, bbox_to_anchor=(0.42, -0.1))
fig.savefig(OUT + 'fig_knobs.pdf', bbox_inches='tight'); fig.savefig(OUT + 'fig_knobs.png', bbox_inches='tight', dpi=300)
print('ok')
