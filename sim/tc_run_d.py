"""V1, V2, V2b, V2E of Table 1 read with one sigma per maturity and one common h; single sigma on the same grid for comparison.
Amendment written and approved before running: projects/tail-capital-amendment-sigma-by-maturity.md (approved 2026-12-26).
Markets: results_c_market_*.csv (V1 analytic). Seeds 80000+s, as in tc_run_c.py. Needs /tmp/fastcf.so (see fastcap.py).
Usage: python3 tc_run_d.py check | run a-b | verdict"""
import glob
import sys
import numpy as np
import pandas as pd
from scipy.interpolate import CubicSpline
import fastcap as fc
import tc_run_c as t

cg, G, TV, MATS = t.cg, t.GRID, t.TVEC, t.MATS
S_EH = np.round(np.arange(.10, .2401, .005), 3); S_CAP = np.round(np.arange(.10, .2401, .02), 2)
FINE = np.round(np.arange(.10, .24001, .0001), 4); HG = np.round(np.arange(0, t.HMAX + 1e-9, .0005), 4)
CASES = {"V1": ("gbm", .20, 0.), "V2": ("merton", .15, .12), "V2b": ("gbm", .15, .12), "V2E": ("merton", .15, .12)}
SN = "s_1M s_3M s_6M s_1Y s_2Y".split()


def mkt(case):
    if case == "V1": return np.array([cg.bs(K, T, .20, c) for T, K, c in G])
    return pd.read_csv(f"results_c_market_{case}.csv").mkt.values


def check():
    D = cg.Draws(80_990)
    for m in ("gbm", "merton"):
        S = cg.paths(D, m, t.theta(m, .17)); print(m, "crossfit", abs(fc.crossfit(np.log(S), G) - t.crossfit(S, D.t)).max(), "capital", abs(fc.loadings(S, G, .2) - t.loadings(S, D.t, cg.DT)).max())


def run(seeds):
    for s in seeds:
        D = cg.Draws(80_000 + s); rows = []
        for model in ("gbm", "merton"):
            P = lambda x: cg.paths(D, model, t.theta(model, x))
            eh = CubicSpline(S_EH, np.array([fc.crossfit(np.log(P(x)), G) for x in S_EH])); cp = CubicSpline(S_CAP, np.array([fc.loadings(P(x), G, .2) for x in S_CAP]))
            E, X, dE, dX = eh(FINE), TV * cp(FINE), eh(FINE, 1), TV * cp(FINE, 1)
            for case, (m, _, _) in CASES.items():
                if m != model: continue
                q = mkt(case); ivm = t.iv(q); w = np.array([1 / cg.bs_vega(K, T, v) ** 2 for (T, K, c), v in zip(G, ivm)]); r = q - E
                h1 = np.clip((w * r * X).sum(1) / (w * X * X).sum(1), 0, t.HMAX); a = (w * (r - h1[:, None] * X) ** 2).sum(1).argmin()
                best = np.empty((len(HG), 5)); arg = np.empty((len(HG), 5), int)
                for j, T in enumerate(MATS):
                    k = TV == T; A, B, C = (w[k] * r[:, k] ** 2).sum(1), (w[k] * r[:, k] * X[:, k]).sum(1), (w[k] * X[:, k] ** 2).sum(1)
                    Q = A - 2 * HG[:, None] * B + HG[:, None] ** 2 * C; arg[:, j] = Q.argmin(1); best[:, j] = Q.min(1)
                b = best.sum(1).argmin()
                for rd, h, ix in (("single", h1[a], [a] * 5), ("by_maturity", HG[b], list(arg[b]))):
                    i = np.repeat(ix, 8); n = np.arange(40); e, x, d = E[i, n], X[i, n], dE[i, n] + h * dX[i, n]; I = (w * x * x).sum(); g = [np.ones(40, bool)] if rd == "single" else [TV == T for T in MATS]
                    use = sum((w * x * x)[k].sum() - (w * d * x)[k].sum() ** 2 / (w * d * d)[k].sum() for k in g); sT = FINE[ix]
                    rows.append([case, s, rd, h, *sT, 100 * np.sqrt(np.nanmean((t.iv(e + h * x) - ivm) ** 2)), I, use, int(np.isin(sT, [FINE[0], FINE[-1]]).any()), int(h in (0, t.HMAX)), int((np.diff(sT ** 2 * MATS) <= 0).any()), t.arb_violations(e + h * x)])
        pd.DataFrame(rows, columns=["case", "seed", "reading", "h_hat", *SN, "iv_rmse", "info_h", "useful_info", "sigma_edge", "h_edge", "var_not_increasing", "arb_viol"]).to_csv(f"results_d_{s}.csv", index=False); print("done", s, flush=True)


def verdict():
    if glob.glob("results_d_[0-9]*.csv"): pd.concat([pd.read_csv(f"results_d_{s}.csv") for s in range(10)]).to_csv("results_d_fit.csv", index=False)
    d = pd.read_csv("results_d_fit.csv"); assert len(d) == 80; out = []
    for (c, r), g in d.groupby(["case", "reading"]):
        _, s0, h0 = CASES[c]; e = 100 * (g[SN] - s0).abs().median(); i = g.h_hat.quantile(.75) - g.h_hat.quantile(.25); n0 = int((g.h_hat <= .01).sum()); ae = (g.h_hat - h0).abs().median()
        ok = bool((e < .05).all() and n0 >= 8) if c == "V1" else bool(ae < .02 and i < .03 and (e < .5).all()) if c == "V2" else ""
        out.append([c, r, g.h_hat.median(), ae, i, g.h_hat.min(), g.h_hat.max(), n0, *g[SN].median(), *e, g.iv_rmse.median(), g.info_h.median(), g.useful_info.median(), *g[["sigma_edge", "h_edge", "var_not_increasing", "arb_viol"]].sum(), ok])
    o = pd.DataFrame(out, columns=["case", "reading", "h_med", "h_abs_err", "h_iqr", "h_min", "h_max", "n_h_le_001", *SN, *["err_" + x for x in SN], "iv_rmse", "info_h", "useful_info", "n_sigma_edge", "n_h_edge", "n_var_not_incr", "n_arb", "met"])
    o.to_csv("results_d_verdict.csv", index=False); print(o.set_index(["case", "reading"]).T.to_string())


if __name__ == "__main__":
    if sys.argv[1] == "run": a, b = map(int, sys.argv[2].split("-")); run(range(a, b + 1))
    else: {"check": check, "verdict": verdict}[sys.argv[1]]()
