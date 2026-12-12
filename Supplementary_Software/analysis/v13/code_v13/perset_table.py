"""SI table: failures per strand set at every reported threshold of Table 3 (and one grid step below for our receiver).
usage: python3 perset_table.py ../results ../latex"""
import json, sys
from scipy.stats import beta
R, L = sys.argv[1], sys.argv[2]
S = {'v13': json.load(open(f'{R}/v13/summary.json')), 'v13b': json.load(open(f'{R}/v13b/summary.json')),
     'v12': json.load(open(f'{R}/v12_summary.json'))}
M = json.load(open(f'{R}/decoder_merged.json'))
LAB = [('song_0d', 'Song 0 d'), ('dnaf_illu', 'DNAformer Illumina'), ('organick', 'Organick id20'), ('meiser_unaged', 'Meiser unaged'),
       ('dnaf_nano', 'DNAformer nanopore'), ('cnr', 'Microsoft CNR'), ('chandak0', 'Chandak exp. 0'), ('antk_f1', 'Antkowiak File 1'),
       ('lietard_capped', 'Lietard capped')]
MN = {'tbma': 'Trellis BMA', 'tbma_pil': 'Trellis BMA', 'abpoa': 'abPOA', 'abpoa_pil': 'abPOA', 'iterative': 'Iterative', 'dnaformer': 'DNAformer', 'turbo': 'this work'}
def hi(k, n): return 1.0 if k == n else beta.ppf(0.995, k + 1, n - k)
rows = []
def row(lab, rec, b, cov, mark=''):
    pts = S[b['run']][f"{b['n']}|{b['method']}"]['points']
    p = [q for q in pts if abs(q['cov'] - cov) < 1e-9][0]
    ps = ' & '.join(f"{p['per_set'][str(s)][1]}/{p['per_set'][str(s)][0]}" for s in range(5))
    worst = max(p['per_set'][str(s)][1] / p['per_set'][str(s)][0] for s in range(5))
    rows.append(f"{lab} & {rec}{mark} & {cov:g} & {p['fails']}/{p['n']} & {hi(p['fails'], p['n']):.3f} & {ps} & {100*worst:.0f}\\%\\\\")
for n, lab in LAB:
    d = M[n]; o = dict(d['turbo']['best'], n=n)
    others = [dict(v['best'], n=n) for k, v in d.items() if k not in ('turbo', '_summary') and v.get('best', {}).get('reached')]
    bo = min(others, key=lambda b: b['thr'])
    row(lab, 'this work', o, o['thr'])
    pts = [q['cov'] for q in S['v13'][f'{n}|turbo']['points'] if q['cov'] < o['thr']]
    if pts: row('', 'this work', o, max(pts), ' (below)')
    row('', MN[bo['method']] + (' (d)' if bo['setting'] == 'dedup' else '') + ('\\(^\\dagger\\)' if bo['run'] == 'v12' else ''), bo, bo['thr'])
t = r"""\begin{table}[!htp]\centering\scriptsize
\caption{\textbf{Failures per strand set at the first certified passing points (exploratory runs).} For each dataset of Table~\ref{tab:decoder}: our receiver at its first certified passing point and one grid step below, and the best published method at its first certified passing point ((d): with identical reads collapsed); failures/trials in total, the exact \(99\%\) upper confidence limit of the file error rate treating trials as independent, failures/trials on each of the five strand sets, and the largest per-set failure fraction. Trials on the same set share its designs and code and were stopped adaptively, so these intervals are descriptive (Supplementary Note~4; the inferential tests are in Supplementary Table~\ref{stab:confirm}); the per-set counts show where failures concentrate. As the stopping rule implies, several reported thresholds of both receivers lie close to the target: upper limits of \(0.089\)--\(0.099\) for our receiver on DNAformer Illumina, Meiser and Microsoft CNR, and \(0.094\)--\(0.099\) for Trellis BMA on DNAformer Illumina, Organick and Meiser; at the same coverages most strand sets have no failure.}\label{stab:perset}
\setlength{\tabcolsep}{3pt}\begin{tabular}{llrrrcccccr}\toprule
Dataset & receiver & \(c\) & total & 99\% UL & set 0 & set 1 & set 2 & set 3 & set 4 & worst set\\\midrule
""" + "\n".join(rows) + "\n\\bottomrule\\end{tabular}\\end{table}\n"
open(f'{L}/si_perset.tex', 'w').write(t); print('\n'.join(rows))
