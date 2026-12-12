"""SI Figs 2 (computational cost) and 3 (decoding waterfalls) for v12b, legends moved off the curves.
Usage: python3 figs_si12b.py OUTDIR  (run in the folder holding the v9 data files bench.json, dec_*.json)."""
import sys
src = open('figs_ncs.py').read().replace("if __name__ == '__main__':", "if False:")
src = src.replace("OUT = './ncs/figures/'", "OUT = sys.argv[1]")
exec(src)
import glob
from matplotlib.ticker import FixedLocator, FixedFormatter, NullFormatter

def fig_scaling_b():
    B = json.load(open('bench.json'))
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(7.08, 2.6), gridspec_kw=dict(wspace=0.3))
    for name, ls in (('array', '-'), ('nanopore', '--')):
        rows = B[name]
        for key, lab, col in (('q1', '1 read', '#2a78d6'), ('q2', '2 reads', '#eb6834'), ('q3', '3 reads', '#b3261e')):
            xs = [r['N'] for r in rows if key in r]; ys = [r[key] for r in rows if key in r]
            ax.plot(xs, ys, color=col, ls=ls, marker='o', ms=3, label=f'{lab}' if name == 'array' else None)
    ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlabel('strand length $N$'); ax.set_ylabel('seconds per strand (one core)')
    ax.xaxis.set_major_locator(FixedLocator([50, 100, 200, 300])); ax.xaxis.set_major_formatter(FixedFormatter(['50', '100', '200', '300']))
    ax.xaxis.set_minor_formatter(NullFormatter())
    lo, hi = ax.get_ylim(); ax.set_ylim(lo, hi * 60)
    ax.axhline(1.0, color=GRID)
    ax.legend(fontsize=6, title='joint likelihood of', title_fontsize=6, loc='upper center', ncol=3, columnspacing=1.0, borderaxespad=0.3)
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
    fig.savefig(OUT + 'fig_scaling.pdf', bbox_inches='tight'); plt.close(fig)

def fig_waterfall_b():
    rows = [d for d in load_dec() if not d['clus'] and d['name'] in DEC_LABEL]
    best = {}
    for d in rows: best[d['name']] = d
    meths = [('cons_hard', 'consensus, hard', '#c3c2b7'), ('cons_soft', 'consensus, soft', '#8f8e88'),
             ('soft', 'per-read soft', '#8fbbeb'), ('turbo', 'per-read soft + iterative', '#2a78d6')]
    fig, axs = plt.subplots(1, 3, figsize=(7.08, 2.5), gridspec_kw=dict(wspace=0.22))
    for p_i, (name, ttl) in enumerate([('meiser_unaged', 'a   array (Meiser)'), ('cnr', 'b   nanopore (CNR)'), ('antk_f1', 'c   photolithographic (Antkowiak)')]):
        axp = axs[p_i]; d = best[name]
        pil = d.get('pilot_every') or 0; Nd = d['N'] - (len(range(pil // 2, d['N'], pil)) if pil else 0)
        K = round(d['rate'] * 2 * Nd * d['S'])
        for m, lab, col in meths:
            tr = d['methods'].get(m, {}).get('trials', {})
            if not tr: continue
            cs = sorted(float(c) for c in tr)
            ber = [max(np.mean([t[1] for t in tr[str(c) if str(c) in tr else (str(int(c)) if str(int(c)) in tr else c)]]) / K, 1e-6) for c in cs]
            axp.plot(cs, ber, color=col, marker='o', ms=2.5, lw=1.2, label=lab if p_i == 0 else None)
        axp.set_yscale('log'); axp.set_ylim(8e-7, 0.5); axp.set_xscale('log'); axp.set_xlim(1, 30)
        axp.set_xticks([1, 2, 5, 10, 20]); axp.set_xticklabels(['1', '2', '5', '10', '20']); axp.xaxis.set_minor_formatter(NullFormatter())
        axp.set_xlabel('reads per strand'); axp.set_title(ttl, loc='left', fontsize=7, weight='bold')
        axp.axhspan(8e-7, 1.5e-6, color='#eaf7f1', lw=0); axp.text(1.1, 1.05e-6, 'file recovered', fontsize=5, color='#008300', va='center')
        if p_i == 0: axp.set_ylabel('information bits in error')
    fig.legend(*axs[0].get_legend_handles_labels(), loc='lower center', ncol=4, fontsize=6.5, bbox_to_anchor=(0.5, 0.0), frameon=False)
    fig.subplots_adjust(bottom=0.27)
    fig.savefig(OUT + 'fig_waterfall.pdf', bbox_inches='tight'); plt.close(fig)

fig_scaling_b(); fig_waterfall_b(); print('ok')
