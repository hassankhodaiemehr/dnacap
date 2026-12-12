"""Wrappers for published DNA-reconstruction algorithms (Sabary, Yucovich, Shapira, Yaakobi, Sci. Rep. 2024;
code github.com/omersabary/Reconstruction): BMA-lookahead (Gopalan et al./Organick et al. 2018), Divider BMA,
Iterative reconstruction and Hybrid; plus partial-order-alignment consensus (abPOA).

The original strand is never given to the algorithms: the input file carries a dummy 'original' of the correct
length (all 'A'), which the programs use only for its length and for their own statistics.
"""
import os, re, subprocess, tempfile
HERE = os.path.dirname(os.path.abspath(__file__))
EXT = os.environ.get('DNACAP_RECON_DIR', os.path.join(HERE, 'ext', 'Reconstruction'))
BIN = {'bmala': os.path.join(EXT, 'BMALA', 'BMALA'), 'divbma': os.path.join(EXT, 'DivBMA', 'DivBMA'),
       'iterative': os.path.join(EXT, 'Iterative', 'DNA'), 'hybrid': os.path.join(EXT, 'Hybrid', 'DNA')}

def _parse(path, out):
    if not os.path.exists(path): return
    txt = open(path).read().split('Cluster Num: ')[1:]
    for blk in txt:
        lines = blk.split('\n')
        out[int(lines[0].strip())] = lines[2].strip()

def reconstruct(clusters, N, algo, maxreads=25, timeout=3600):
    """clusters: list of non-empty lists of read strings. Returns list of estimates (same order)."""
    if algo == 'abpoa': return [poa(c, maxreads) for c in clusters]
    with tempfile.TemporaryDirectory() as d:
        inp = os.path.join(d, 'in.txt')
        with open(inp, 'w') as f:
            for c in clusters:
                f.write('A' * N + '\n*****************************\n')
                for r in c[:maxreads]: f.write(r + '\n')
                f.write('\n\n')
        subprocess.run([BIN[algo], inp, d], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=timeout, cwd=d)
        est = {}
        _parse(os.path.join(d, 'output-results-success.txt'), est); _parse(os.path.join(d, 'output-results-fail.txt'), est)
    # cluster numbering starts at 0 in BMALA/DivBMA and at 1 in Iterative/Hybrid
    b = 0 if algo in ('bmala', 'divbma') else 1
    return [est.get(i + b, c[0]) for i, c in enumerate(clusters)]

_ab = None
def poa(reads, maxreads=25):
    global _ab
    import pyabpoa
    if _ab is None: _ab = pyabpoa.msa_aligner()
    reads = reads[:maxreads]
    if len(reads) == 1: return reads[0]
    res = _ab.msa(reads, out_cons=True, out_msa=False)
    return res.cons_seq[0] if res.cons_seq else reads[0]
