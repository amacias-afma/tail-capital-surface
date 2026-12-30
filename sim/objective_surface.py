"""Objective J(sigma, h) of the calibration on a grid. Design written before running:
projects/tail-capital-objective-surface-design.md (2026-12-24). Descriptive. Seed 0 of the calibration (80000).
Usage: python3 objective_surface.py merton|gbm   -> results_objective_<family>.csv (E and Cap per sigma and option)"""
import sys
import numpy as np
import pandas as pd
from scipy.interpolate import CubicSpline
import tc_run_c as t

cg, fam = t.cg, sys.argv[1]
SIG = np.round(np.arange(0.14, 0.2201, 0.005), 3); NODES = np.array([0.14, 0.16, 0.18, 0.20, 0.22])
D = cg.Draws(80_000)
P = lambda s: cg.paths(D, fam, t.theta(fam, s))
cap = CubicSpline(NODES, np.array([t.loadings(P(s), D.t, cg.DT) for s in NODES]), axis=0)
rows = []
for s in SIG:
    e, c = t.crossfit(P(s), D.t), cap(s)
    rows += [[s, round(T, 4), K, "call" if cl else "put", T, e[i], c[i]] for i, (T, K, cl) in enumerate(t.GRID)]
    print(s, flush=True)
pd.DataFrame(rows, columns=["sigma", "T", "K", "type", "T_exact", "EH", "cap"]).to_csv(f"results_objective_{fam}.csv", index=False)
