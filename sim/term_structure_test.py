"""One sigma against one sigma per maturity when the diffusion volatility changes with maturity.
Design written and approved before running: research/term-structure-test-design.md (2026-12-24).
Three Merton markets with charge 0.12 (constant, rising, falling sigma_T), two readings (R1 one sigma, R2 one sigma_T
per maturity), 10 seeds 94000+s. Fixed sigma nodes 0.10-0.24, not using the truth. Market capital: seed 424243, as in V2.
Usage: python3 term_structure_test.py market | desk a-b | verdict"""
import glob
import sys
import numpy as np
import pandas as pd
from scipy.interpolate import CubicSpline
import tc_run_c as t

cg, G, TV, MATS, H0 = t.cg, t.GRID, t.TVEC, t.MATS, 0.12
CURVES = {"constant": [.15] * 5, "rising": [.12, .13, .14, .15, .16], "falling": [.18, .17, .16, .15, .14]}
S_EH = np.round(np.arange(.10, .2401, .005), 3); S_CAP = np.round(np.arange(.10, .2401, .02), 2)
FINE = np.round(np.arange(.10, .24001, .0001), 4); HG = np.round(np.arange(0, t.HMAX + 1e-9, .0005), 4)


def paths_curve(D, curve):
    """Merton paths with piecewise-constant forward variance matching sigma_T at each maturity."""
    n = np.round(np.array(MATS) / cg.DT).astype(int); tot = np.array(curve) ** 2 * np.array(MATS)
    fv = np.diff(np.r_[0, tot]) / np.diff(np.r_[0, MATS]); assert (fv > 0).all()
    v = np.repeat(fv, np.diff(np.r_[0, n]))
    mu, de, lam = t.TB0["mu"], t.TB0["delta"], cg.TRUE_B["lam"]
    k = np.exp(mu + de * de / 2) - 1
    inc = (cg.R - lam * k - v / 2) * cg.DT + np.sqrt(v * cg.DT) * D.Z + mu * D.N + de * D.sqrtN * D.Xi
    return cg.S0 * np.exp(np.concatenate([np.zeros((len(inc), 1)), np.cumsum(inc, 1)], 1))


def market():
    out = []
    cg.M = t.NTRAIN + 60_000; D = cg.Draws(424_243)
    for name, c in CURVES.items():
        S = paths_curve(D, c)
        if name == "constant":
            assert np.allclose(S, cg.paths(D, "merton", t.theta("merton", .15)))
        cap = t.loadings(S, D.t, cg.DT)
        for i, (T, K, o) in enumerate(G):
            e = cg.merton(K, T, o, c[MATS.index(T)], t.TB0["lam"], t.TB0["mu"], t.TB0["delta"])
            out.append([name, T, K, "call" if o else "put", c[MATS.index(T)], e, cap[i], e + H0 * T * cap[i]])
    pd.DataFrame(out, columns="market T K type sigma_T EH cap_true mkt".split()).to_csv("results_term_market.csv", index=False)


def desk(seeds):
    mk = pd.read_csv("results_term_market.csv")
    for s in seeds:
        D = cg.Draws(94_000 + s); P = lambda x: cg.paths(D, "merton", t.theta("merton", x))
        E = CubicSpline(S_EH, np.array([t.crossfit(P(x), D.t) for x in S_EH]))(FINE)
        X = TV * CubicSpline(S_CAP, np.array([t.loadings(P(x), D.t, cg.DT) for x in S_CAP]))(FINE)
        rows = []
        for name in CURVES:
            m = mk[mk.market == name].mkt.values
            w = np.array([1 / cg.bs_vega(K, T, v) ** 2 for (T, K, o), v in zip(G, t.iv(m))]); r = m - E
            h = np.clip((w * r * X).sum(1) / (w * X * X).sum(1), 0, t.HMAX)
            J = (w * (r - h[:, None] * X) ** 2).sum(1); a = J.argmin()
            rows.append([s, name, "R1", h[a], 100 * np.sqrt(J[a] / 40), *[FINE[a]] * 5, int(a in (0, len(FINE) - 1)), int(h[a] in (0, t.HMAX))])
            best = np.empty((len(HG), 5)); arg = np.empty((len(HG), 5), int)
            for j, T in enumerate(MATS):
                q = TV == T; A, B, C = (w[q] * r[:, q] ** 2).sum(1), (w[q] * r[:, q] * X[:, q]).sum(1), (w[q] * X[:, q] ** 2).sum(1)
                Q = A - 2 * HG[:, None] * B + HG[:, None] ** 2 * C
                arg[:, j] = Q.argmin(1); best[:, j] = Q.min(1)
            b = best.sum(1).argmin(); sT = FINE[arg[b]]
            rows.append([s, name, "R2", HG[b], 100 * np.sqrt(best[b].sum() / 40), *sT, int(np.isin(sT, [FINE[0], FINE[-1]]).any()), int(HG[b] in (0, t.HMAX))])
        cols = "seed market reading h_hat err s_1M s_3M s_6M s_1Y s_2Y sigma_edge h_edge".split()
        pd.DataFrame(rows, columns=cols).to_csv(f"results_term_desk_{s}.csv", index=False); print("done", s, flush=True)


def verdict():
    d = pd.concat([pd.read_csv(f) for f in sorted(glob.glob("results_term_desk_*.csv"))]); out = []
    assert len(d) == 60
    for (m, r), g in d.groupby(["market", "reading"], sort=False):
        q = g.h_hat.quantile
        e, i = (g.h_hat - H0).abs().median(), q(.75) - q(.25)
        out.append([m, r, q(.5), e, i, bool(e < .02 and i < .03), g.err.median(), *g[["s_1M", "s_3M", "s_6M", "s_1Y", "s_2Y"]].median(), g.sigma_edge.sum(), g.h_edge.sum(), g.h_hat.min(), g.h_hat.max()])
    o = pd.DataFrame(out, columns="market reading h_median abs_err_median h_iqr recovers fit_err s_1M s_3M s_6M s_1Y s_2Y n_sigma_edge n_h_edge h_min h_max".split())
    o.to_csv("results_term_verdict.csv", index=False); print(o.round(4).to_string())


if sys.argv[1] == "market": market()
elif sys.argv[1] == "desk": a, b = map(int, sys.argv[2].split("-")); desk(range(a, b + 1))
else: verdict()
