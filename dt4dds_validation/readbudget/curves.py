"""Shared functions for the read-budget predictors (lower-limit information curve and dropout-only curve)."""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, HERE)
from predict import coverage_counts, law, curves

GRID = np.round(np.arange(0.5, 14.0001, 0.01), 2)

def setting_curves(name, tag=None, calib_dir=None):
    tag = tag or f'{name}_cal'; calib_dir = calib_dir or os.path.join(HERE, 'calib')
    air = json.load(open(os.path.join(calib_dir, f'air_{name}.json')))
    up, lo, mlo, est, z = curves(air)
    n_all = coverage_counts(tag, False); n_full = coverage_counts(tag, True); cbar = n_all.mean()
    L = np.array([law(n_full, c / cbar) @ lo for c in GRID])               # measured lower limit (bits/nt)
    D = np.array([2.0 * (1.0 - law(n_all, c / cbar)[0]) for c in GRID])     # dropout-only: unread strands erased, read strands perfect
    U = np.array([law(n_all, c / cbar) @ up for c in GRID])                 # fitted-model upper limit (floor)
    return dict(L=L, D=D, U=U)

def first_cross(curve, target):
    i = np.nonzero(curve >= target)[0]
    return float(GRID[i[0]]) if len(i) else None

def value_at(curve, c):
    return float(np.interp(c, GRID, curve))
