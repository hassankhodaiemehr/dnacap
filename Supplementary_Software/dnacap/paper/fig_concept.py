"""Figure 1: concept figure (real reads of one strand, alignment lattice, pool coverage, workflow)."""
import json, re, collections, numpy as np, edlib
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle, FancyArrowPatch, Polygon
import figs_ncs as F
from pool import coverage_law
import audit as AU
INK, INK2 = F.INK, F.INK2
BASEC = {'A': '#1baf7a', 'C': '#2a78d6', 'G': '#eda100', 'T': '#e34948'}
ERR = '#b3261e'

def reads_example():
    refs = [l.strip() for l in open('../data/proc/meiser_unaged.pp.ref.fa') if not l.startswith('>')]
    by = collections.defaultdict(list)
    for l in open('../data/proc/meiser_unaged.pp'):
        if l.startswith('#'): continue
        t = l.rstrip('\n').split('\t')
        if t[2] == '1': by[int(t[0])].append(t[1])
    d = 5251; v = by[d][:12]
    return refs[d], [v[i] for i in (0, 1, 3, 8, 10)]

def align_cols(read, ref, W):
    """per reference position: ('=',b) match, ('X',b) substitution, ('D',None) deletion; insertions as {pos: str} (before pos)"""
    cg = edlib.align(read, ref, task='path')['cigar']
    i = j = 0; cols = {}; ins = collections.defaultdict(str)
    for n, op in re.findall(r'(\d+)([=XID])', cg):
        n = int(n)
        for _ in range(n):
            if op in '=X': cols[j] = (op, read[i]); i += 1; j += 1
            elif op == 'D': cols[j] = ('D', None); j += 1
            else: ins[j] += read[i]; i += 1
    return {k: v for k, v in cols.items() if k < W}, {k: v for k, v in ins.items() if k <= W}

def panel_reads(ax):
    ref, reads = reads_example(); W = 30
    ax.set_xlim(-6.2, W + 0.6); ax.set_ylim(-len(reads) - 1.45, 1.55); ax.axis('off')
    def cell(x, y, b, kind):
        fc = BASEC[b] if b else 'white'
        if kind == '=':
            ax.add_patch(Rectangle((x + 0.06, y - 0.42), 0.88, 0.84, fc=fc, ec='none', alpha=0.28))
            ax.text(x + 0.5, y, b, ha='center', va='center', fontsize=5.6, color=INK2, family='DejaVu Sans Mono')
        elif kind == 'design':
            ax.add_patch(Rectangle((x + 0.06, y - 0.42), 0.88, 0.84, fc=fc, ec='none', alpha=0.9))
            ax.text(x + 0.5, y, b, ha='center', va='center', fontsize=5.6, color='white', weight='bold', family='DejaVu Sans Mono')
        elif kind == 'X':
            ax.add_patch(Rectangle((x + 0.06, y - 0.42), 0.88, 0.84, fc=fc, ec=ERR, lw=1.1, alpha=0.95))
            ax.text(x + 0.5, y, b, ha='center', va='center', fontsize=5.6, color='white', weight='bold', family='DejaVu Sans Mono')
        elif kind == 'D':
            ax.add_patch(Rectangle((x + 0.06, y - 0.42), 0.88, 0.84, fc='white', ec=ERR, lw=0.9, ls=(0, (1.5, 1.2))))
    for j in range(W): cell(j, 0.6, ref[j], 'design')
    ax.text(-0.5, 0.6, 'designed strand', ha='right', va='center', fontsize=6.3, color=INK, weight='bold')
    for r_i, rd in enumerate(reads):
        y = -r_i - 0.9
        cols, ins = align_cols(rd, ref, W)
        for j in range(W):
            op, b = cols.get(j, ('=', ref[j]))
            cell(j, y, b, op)
        for j, s in ins.items():
            ax.add_patch(Polygon([[j - 0.02, y + 0.5], [j + 0.22, y + 0.85], [j - 0.26, y + 0.85]], closed=True, fc=ERR, ec='none'))
            ax.text(j - 0.55, y + 0.72, s, ha='center', va='center', fontsize=4.8, color=ERR, weight='bold', family='DejaVu Sans Mono')
        ax.text(-0.5, y, f'read {r_i + 1}', ha='right', va='center', fontsize=6.0, color=INK2)
    # legend
    yl = -len(reads) - 1.05
    ax.add_patch(Rectangle((0.06, yl - 0.35), 0.88, 0.7, fc=BASEC['G'], ec=ERR, lw=1.1)); ax.text(1.3, yl, 'substitution', va='center', fontsize=5.8, color=INK2)
    ax.add_patch(Rectangle((8.06, yl - 0.35), 0.88, 0.7, fc='white', ec=ERR, lw=0.9, ls=(0, (1.5, 1.2)))); ax.text(9.3, yl, 'deletion', va='center', fontsize=5.8, color=INK2)
    ax.add_patch(Polygon([[15.5, yl - 0.3], [15.78, yl + 0.32], [15.22, yl + 0.32]], closed=True, fc=ERR, ec='none')); ax.text(16.3, yl, 'insertion', va='center', fontsize=5.8, color=INK2)
    ax.text(21.5, yl, 'Meiser et al., first 30 nt', va='center', fontsize=5.2, color=INK2, style='italic')
    ax.set_title('a   Real reads of one stored strand', loc='left', fontsize=7.5, weight='bold')

def lattice_posterior(x, y, pi=0.08, pd=0.08, ps=0.04):
    """state posterior on the (N+1) x (M+1) lattice of the constant-rate channel (at most one insertion per slot)."""
    N, M = len(x), len(y); pc = 1 - pd - ps
    e = lambda a, b: pc if a == b else ps / 3
    F_ = np.zeros((N + 1, M + 1)); F_[0, 0] = 1
    for i in range(N + 1):
        for j in range(M + 1):
            if i == 0 and j == 0: continue
            v = 0
            if i > 0:
                v += F_[i - 1, j] * (1 - pi) * pd
                if j > 0: v += F_[i - 1, j - 1] * (1 - pi) * e(x[i - 1], y[j - 1])
                if j > 1: v += F_[i - 1, j - 2] * pi / 4 * e(x[i - 1], y[j - 1])
                if j > 0: v += F_[i - 1, j - 1] * pi / 4 * pd
            F_[i, j] = v
    B_ = np.zeros((N + 1, M + 1)); B_[N, M] = 1
    for i in range(N, -1, -1):
        for j in range(M, -1, -1):
            if i == N and j == M: continue
            v = 0
            if i < N:
                v += B_[i + 1, j] * (1 - pi) * pd
                if j < M: v += B_[i + 1, j + 1] * (1 - pi) * e(x[i], y[j])
                if j < M - 1: v += B_[i + 1, j + 2] * pi / 4 * e(x[i], y[j + 1])
                if j < M: v += B_[i + 1, j + 1] * pi / 4 * pd
            B_[i, j] = v
    P = F_ * B_; return P / P[N, M] if P[N, M] > 0 else P

def panel_lattice(ax):
    x = 'GATTACAG'; y = 'GTTACCAG'          # deletion of A at position 2, insertion of C
    P = lattice_posterior(x, y)
    N, M = len(x), len(y)
    ax.imshow(np.sqrt(P.T), cmap=matplotlib.colors.LinearSegmentedColormap.from_list('b', ['#ffffff', '#cfe0f5', '#2a78d6']),
              origin='upper', extent=(-0.5, N + 0.5, M + 0.5, -0.5), vmin=0, vmax=1, aspect='equal')
    for i in range(N + 1): ax.axvline(i - 0.5, color='#d7d6d1', lw=0.4)
    for j in range(M + 1): ax.axhline(j - 0.5, color='#d7d6d1', lw=0.4)
    js = [int(np.argmax(P[i])) for i in range(N + 1)]
    for i in range(N):
        j0, j1 = js[i], js[i + 1]
        if j1 - j0 == 1: segs = [((i, j0), (i + 1, j1), INK)]
        elif j1 == j0: segs = [((i, j0), (i + 1, j1), ERR)]
        else: segs = [((i, j0), (i, j0 + 1), ERR), ((i, j0 + 1), (i + 1, j1), INK)]
        for (a0, b0), (a1, b1), col in segs:
            ax.add_patch(FancyArrowPatch((a0, b0), (a1, b1), arrowstyle='-|>', mutation_scale=6, lw=1.1, color=col, shrinkA=3, shrinkB=3))
    ax.set_xticks(np.arange(1, N + 1) - 0.5); ax.set_xticklabels(list(x), fontsize=6, family='DejaVu Sans Mono')
    ax.set_yticks(np.arange(1, M + 1) - 0.5); ax.set_yticklabels(list(y), fontsize=6, family='DejaVu Sans Mono')
    ax.tick_params(length=0, top=False, right=False, labeltop=True, labelbottom=False)
    ax.grid(False)
    ax.set_xlabel('strand position $i$', fontsize=6.5, labelpad=2); ax.xaxis.set_label_position('top')
    ax.set_ylabel('read position $j$', fontsize=6.5)
    ax.text(0.5 * N, M + 1.15, 'diagonal: base read     red: deletion (\u2192) / insertion (\u2193)\nshading: posterior probability of the alignment',
            ha='center', va='top', fontsize=5.3, color=INK2, linespacing=1.4)
    ax.set_xlim(-0.5, N + 0.5); ax.set_ylim(M + 0.5, -0.5)
    ax.set_xticks(np.arange(1, N + 1) - 0.5)
    ax.set_title('b   Alignment lattice', loc='left', fontsize=7.5, weight='bold', pad=14)

def panel_pool(ax):
    w = AU.abundance('song_0d'); w = w / w.mean()
    ax.hist(np.clip(w, 0, 3.5), bins=40, color='#2a78d6', alpha=0.85, edgecolor='white', lw=0.3, density=True)
    ax.set_xlabel('relative abundance of a strand', fontsize=6.5); ax.set_ylabel('density', fontsize=6.5)
    ax.set_xlim(0, 3.5)
    ins = ax.inset_axes([0.56, 0.40, 0.41, 0.50])
    for c, col in ((2, '#9cc3ee'), (5, '#2a78d6')):
        pi = coverage_law(w, c, 15); ins.bar(np.arange(16) + (0.2 if c == 5 else -0.2), pi, width=0.4, color=col, label=f'$c={c}$')
    ins.set_xticks([0, 5, 10, 15]); ins.tick_params(labelsize=4.8, length=1.5); ins.set_xlabel('reads per strand', fontsize=5, labelpad=1); ins.set_yticks([])
    ins.legend(fontsize=4.8, loc='upper right', frameon=False, handlelength=1); ins.grid(False)
    ax.set_title('c   Pool: uneven coverage', loc='left', fontsize=7.5, weight='bold')

def panel_flow(ax):
    ax.set_xlim(0, 100); ax.set_ylim(0, 40); ax.axis('off')
    steps = [('1', 'Reads', '17 public datasets,\n6.2 M reads + designs', '#eef4fc'),
             ('2', 'Channel', 'EM on alignment\nlattices (panel b)', '#eef4fc'),
             ('3', 'Information', 'proved bounds and\nrates measured on reads', '#eaf7f1'),
             ('4', 'Pool', 'coverage law (panel c),\ndropouts, index cost', '#eaf7f1')]
    xs = [0.5, 25.5, 50.5, 75.5]; w = 23.5
    for (num, t, sub, col), x in zip(steps, xs):
        ax.add_patch(FancyBboxPatch((x, 22), w, 15.5, boxstyle='round,pad=0.25,rounding_size=1.5', fc=col, ec='#a8a7a0', lw=0.6))
        ax.add_patch(matplotlib.patches.Circle((x + 3.0, 33.6), 1.9, fc='#2a78d6', ec='none'))
        ax.text(x + 3.0, 33.6, num, ha='center', va='center', color='white', fontsize=5.6, weight='bold')
        ax.text(x + 6.0, 33.6, t, ha='left', va='center', fontsize=6.2, weight='bold', color=INK)
        ax.text(x + w / 2, 27.3, sub, ha='center', va='center', fontsize=4.9, color=INK2, linespacing=1.35)
    for x in xs[:-1]:
        ax.add_patch(FancyArrowPatch((x + w + 0.25, 29.7), (x + w + 1.75, 29.7), arrowstyle='-|>', mutation_scale=6, lw=0.8, color='#52514e'))
    outs = [('Capacity', 'pinned within\n0.03 bits/nt (array)'), ('Audit', 'published systems:\n18% to 96\u2013100%'),
            ('Decoder', '14\u201350% fewer reads;\n3 reads where consensus fails'), ('Cost', 'optimum at high\ncoverage today')]
    for k, (t, sub) in enumerate(outs):
        x = 0.5 + k * 25
        ax.add_patch(FancyBboxPatch((x, 1.5), w, 15, boxstyle='round,pad=0.25,rounding_size=1.5', fc='#f6f0fc', ec='#a8a7a0', lw=0.6))
        ax.text(x + w / 2, 12.6, t, ha='center', va='center', fontsize=6.2, weight='bold', color='#4b3bb3')
        ax.text(x + w / 2, 6.3, sub, ha='center', va='center', fontsize=4.9, color=INK2, linespacing=1.35)
    for k in range(4):
        x = 0.5 + k * 25 + w / 2
        ax.add_patch(FancyArrowPatch((x, 21.6), (x, 17.0), arrowstyle='-|>', mutation_scale=6, lw=0.7, color='#a8a7a0'))
    ax.set_title('d   Workflow and main results', loc='left', fontsize=7.5, weight='bold')

def fig_concept_split():
    fig = plt.figure(figsize=(7.08, 2.75))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.75, 1], wspace=0.18)
    ax_a = fig.add_subplot(gs[0]); ax_b = fig.add_subplot(gs[1])
    panel_reads(ax_a); panel_lattice(ax_b)
    fig.savefig(F.OUT + 'fig_schematic_ab.pdf', bbox_inches='tight'); fig.savefig(F.OUT + 'fig_schematic_ab.png', bbox_inches='tight', dpi=600); plt.close(fig)
    fig = plt.figure(figsize=(2.35, 2.3)); ax_c = fig.add_subplot(111); panel_pool(ax_c)
    fig.savefig(F.OUT + 'fig_schematic_c.pdf', bbox_inches='tight'); fig.savefig(F.OUT + 'fig_schematic_c.png', bbox_inches='tight', dpi=600); plt.close(fig)

def fig_concept():
    fig = plt.figure(figsize=(7.08, 5.3))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.75, 1], height_ratios=[1.05, 1], wspace=0.18, hspace=0.32)
    ax_a = fig.add_subplot(gs[0, 0]); ax_b = fig.add_subplot(gs[0, 1])
    gs2 = gs[1, :].subgridspec(1, 2, width_ratios=[1, 2.1], wspace=0.12)
    ax_c = fig.add_subplot(gs2[0]); ax_d = fig.add_subplot(gs2[1])
    panel_reads(ax_a); panel_lattice(ax_b); panel_pool(ax_c); panel_flow(ax_d)
    fig.savefig(F.OUT + 'fig_schematic.pdf', bbox_inches='tight'); plt.close(fig)

if __name__ == '__main__':
    fig_concept_split(); print('ok')
