"""Main-text Table 3 and SI Table 6 for the decoder benchmark; numbers for the text."""
import json, os, numpy as np
import figs_ncs as F
T = F.bench_table(); S = json.load(open('decoder_summary.json'))
O = './ncomms/'
def cell(e):
    if not e: return ''
    if e['cmin'] is not None: return f"{e['cmin']:g}" + (r"\(^{\rm p}\)" if e.get('pil') else '')
    return f"--- ({e['max_tested']:g})" if e['max_tested'] else '---'
cols = [('turbo', 'this work'), ('turbo_np', 'no pilots'), ('dnaformer', 'DNAformer'), ('iterative', 'Iterative'), ('abpoa', 'abPOA'), ('bmala', 'BMA-LA'), ('cons_hard', 'vote cons.')]
rows = []
for n in F.ORDER_DEC:
    t = T[n]; s = S.get(n, {})
    t = dict(t)
    if 'turbo_np' not in t: t['turbo_np'] = dict(cmin=None, max_tested=None, same=True)
    cells = [('=' if (m == 'turbo_np' and t[m].get('same')) else cell(t.get(m))) for m, _ in cols]
    rows.append(f"{F.DEC_LABEL[n]} & {t['density']:.2f} & " + ' & '.join(cells) + f" & {s.get('lim_up', '')} / {s.get('lim_lo', '')}\\\\")
tab = r"""\begin{table}[!t]\centering\small
\caption{\textbf{Decoding files from real reads.} Mean reads per strand at which a file stored in the same outer code over 1{,}500 strands is recovered in at least two of three read subsamples, for our iterative receiver and for published reconstruction methods (no pilots: our receiver without pilot bases, same density; =: array datasets, decoded without pilots throughout; DNAformer: better of soft output and calibrated hard decisions, Bar-Lev datasets only; Iterative reconstruction and BMA-lookahead: authors' implementations; abPOA: partial-order-alignment consensus; vote cons.: alignment-and-vote consensus); published methods: better of their pilot-free configuration and pilot-anchored reconstruction (\(^{\rm p}\): pilot-anchored better); ---~(\(x\)): not recovered up to \(x\) reads per strand (the largest coverage available or tested). Density: information bits per nucleotide, identical for all receivers. Limit: smallest mean coverage at which the pool-level upper limit, and the measured-rate lower limit, reach the density.}\label{tab:decoder}
\setlength{\tabcolsep}{3.5pt}\begin{adjustbox}{max width=\textwidth}\begin{tabular}{lrccccccccc}\toprule
Dataset & density & """ + ' & '.join(c for _, c in cols) + r""" & limit (UB / LB)\\\midrule
""" + '\n'.join(rows) + r"""
\bottomrule\end{tabular}\end{adjustbox}\end{table}"""
open(O + 'tab_decoder_nc.tex', 'w').write(tab)
# numbers
sav = {}; fail = {}
for n in F.ORDER_DEC:
    t = T[n]; ours = t['turbo']['cmin']
    pub = {m: t[m] for m in ('dnaformer', 'iterative', 'abpoa', 'bmala') if m in t}
    dec = [e['cmin'] for e in pub.values() if e['cmin'] is not None]
    if dec: sav[n] = (ours, min(dec), 100 * (1 - ours / min(dec)))
    elif pub: fail[n] = (ours, max(e['max_tested'] or 0 for e in pub.values()))
json.dump(dict(T=T, saving=sav, fail=fail), open('bench_summary.json', 'w'), indent=1)
print(json.dumps(sav, indent=0)); print(json.dumps(fail))
