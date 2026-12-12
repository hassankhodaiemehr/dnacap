"""SI Fig. 4 (robustness) for v12b: panels a and c as in v11; panel b now shows the v14 clustering check
(coverage for FER < 10% at 99% confidence, ideal vs design-free clusters, our receiver and Trellis BMA).
Usage: python3 figs_robust12b.py OUTDIR  (v9 data files, context.json and summary_clus.json in the working folder)."""
import sys
src = open('figs_ncs11.py').read().replace("if __name__ == '__main__':", "if False:")
src = '\n'.join(l for l in src.split('\n') if not l.startswith('OUT = '))
OUT = sys.argv[1]
exec(src)
OUT = sys.argv[1]
S = json.load(open('summary_clus.json'))
DS = [('song_0d', 'Song 0 d', 'tbma'), ('organick', 'Organick id20', 'tbma'), ('meiser_unaged', 'Meiser unaged', 'tbma'),
      ('cnr', 'Microsoft CNR', 'tbma_pil'), ('chandak0', 'Chandak exp. 0', 'tbma_pil'), ('antk_f1', 'Antkowiak File 1', 'tbma_pil'),
      ('lietard_capped', 'Lietard capped', 'tbma_pil')]

def panel_b(ax):
    for i, (n, lab, tb) in enumerate(DS):
        y = len(DS) - 1 - i
        for m, col, mk, dy in (('turbo', '#2a78d6', 'o', 0.14), (tb, '#8f8e88', 's', -0.14)):
            v = S[f'{n}|{m}']; a, b = v['ideal'], v['clustered']
            ax.plot([a, b], [y + dy, y + dy], color=col, lw=1.0)
            ax.plot(b, y + dy, mk, color=col, ms=5.5, mfc='white', mew=1.0)
            ax.plot(a, y + dy, mk, color=col, ms=2.6)
    ax.set_yticks(range(len(DS))); ax.set_yticklabels([d[1] for d in DS][::-1], fontsize=5.4)
    ax.set_xlim(2.4, 6.4); ax.set_ylim(-0.6, len(DS) - 0.4); ax.set_xlabel('reads per strand (FER $<10\\%$)'); ax.grid(axis='y', visible=False)
    from matplotlib.lines import Line2D
    hs = [Line2D([], [], color='#2a78d6', marker='o', ls='', ms=3.5), Line2D([], [], color='#8f8e88', marker='s', ls='', ms=3.5),
          Line2D([], [], color='0.3', marker='o', ls='', ms=2.6), Line2D([], [], color='0.3', marker='o', ls='', ms=5.5, mfc='white')]
    ax.legend(hs, ['this work', 'Trellis BMA', 'ideal clusters', 'design-free'], fontsize=5, ncol=2, loc='upper center',
              bbox_to_anchor=(0.5, -0.2), frameon=False, handletextpad=0.2, columnspacing=0.8)
    ax.set_title('b   imperfect clustering', loc='left', fontsize=7, weight='bold')

src_f = src[src.index('def fig_robust():'):src.index('def fig_scaling():')]
a = src_f.index('    ax = axs[1]\n'); b = src_f.index('    ax = axs[2]\n')
src_f = src_f[:a] + '    ax = axs[1]\n    panel_b(ax)\n' + src_f[b:]
src_f = src_f.replace("for nm in ('figS_robust', 'fig_robust'):", "for nm in ('fig_robust',):")
src_f = src_f.replace("wspace=0.75", "wspace=0.9").replace("'deletion rate relative to isolated bases'", "'deletion rate vs isolated bases'")
exec(src_f)
fig_robust(); print('ok')
