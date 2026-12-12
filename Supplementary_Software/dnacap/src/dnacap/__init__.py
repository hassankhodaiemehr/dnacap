"""dnacap: information limits of DNA data storage from sequencing reads.

Fit a position-dependent insertion/deletion/substitution channel to (design, read) pairs, compute proved bounds on
capacity for k reads, measure achievable information rates (AIRs) directly from reads, turn them into pool-level
rates for any coverage law, find the cost-optimal coverage, and decode files from reads with a soft iterative receiver.

Quick start (Python):
    import dnacap as dc
    data = dc.load_pairs('reads.tsv', 'designs.fa')       # or dc.simulate(...)
    ch = dc.fit_channel(data)                              # Channel object (save with ch.save('model.json'))
    b = dc.bounds(ch, ks=[1, 2, 3])                         # Theorem 1 sandwich, uniqueness length, block cap
    a = dc.air(data, ch)                                    # single-read achievable rate measured on reads
    pr = dc.pool_rate({1: 1.5, 2: 1.8, 3: 1.9}, abundance, coverage=5)
Command line: `dnacap --help`.
"""
import os, sys, subprocess, json
__version__ = '1.0.0'
_CORE = os.path.join(os.path.dirname(os.path.abspath(__file__)), '_core')

def _build(force=False):
    """Compile the C kernels (fit.c, ids.c, detect.c) next to the sources if needed."""
    cc = os.environ.get('CC', 'cc')
    for name in ('fit', 'ids', 'detect'):
        so = os.path.join(_CORE, f'lib{name}.so'); src = os.path.join(_CORE, f'{name}.c')
        if force or not os.path.exists(so) or os.path.getmtime(so) < os.path.getmtime(src):
            flags = ['-O3', '-shared', '-fPIC'] + (['-fopenmp'] if name == 'fit' else [])
            r = subprocess.run([cc, *flags, '-o', so, src, '-lm'], capture_output=True, text=True)
            if r.returncode and name == 'fit':      # retry without OpenMP
                r = subprocess.run([cc, '-O3', '-shared', '-fPIC', '-o', so, src, '-lm'], capture_output=True, text=True)
            if r.returncode: raise RuntimeError(f'compiling {src} failed:\n{r.stderr}')

_build()
if _CORE not in sys.path: sys.path.insert(0, _CORE)

from .api import (Channel, load_pairs, load_clusters, simulate, fit_channel, bounds, air, coverage_law, pool_rate,
                  cost_optimum, decode_experiment)
__all__ = ['Channel', 'load_pairs', 'load_clusters', 'simulate', 'fit_channel', 'bounds', 'air', 'coverage_law',
           'pool_rate', 'cost_optimum', 'decode_experiment']
