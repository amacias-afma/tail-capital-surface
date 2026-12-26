"""Stage 0: can a capital charge be measured here? Design approved before running: projects/tail-capital-stage0-redesign.md.
Three underlyings, one sigma per maturity, one common h; readings PF (jumps fixed) and PL (jumps fitted).
Build first: gcc -O3 -march=native -ffast-math -shared -fPIC fastcf.c -o /tmp/fastcf.so -lm
Usage: python3 stage0_test.py run s0-s1 (seeds 100-139; about 8 min per seed) | verdict"""
import os
import sys
import numpy as np
import pandas as pd
from scipy.interpolate import CubicSpline
from scipy.optimize import least_squares
import common_h_test as c

MATS, TV, IT, N40 = c.MATS, c.TV, c.IT, np.arange(40)
OUT = os.environ.get("STAGE0_DIR", "/home/claude/stage0"); os.makedirs(OUT, exist_ok=True)
KINF, HREF, HMIN, Z5, Z20 = 1.3, .06, .02, 1.645, .842
# case: market law, true h, desk measure
CASES = {"E1": ("desk", 0., "jumps"), "E2": ("desk", .12, "jumps"), "E3": ("desk", .04, "jumps"), "E4": ("esscher", 0., "jumps"), "E5": ("esscher", .12, "jumps"),
         "E6": ("desk", 0., "nojumps"), "E7": ("desk", .12, "nojumps"), "E9": ("bs", 0., "nojumps")}


class Desk:
    """Fair value and capital of underlying i under the desk measure, on a sigma grid."""
    def __init__(self, i, s, kind):
        a = c.A[i]; self.a, self.i, self.seed, self.kind = a, i, 97_000 + 100 * i + s - 100, kind; jumps = kind == "jumps"
        self.j = a["j"] if jumps else (0., -.05, a["j"][2]); self.hi = 1.2 if jumps else 1.5
        sE = a["v"] * np.linspace(.5, self.hi, 29 if jumps else 41); sC = a["v"] * np.linspace(.5, self.hi, 8 if jumps else 11)
        fn = f"{OUT}/grid_{kind}_{i}_{s}.npz"; D = c.Draws(self.seed)
        if not os.path.exists(fn):
            E = np.array([c.fc.crossfit(D.lnS(x * x, j=self.j), a["grid"]) for x in sE]); C = np.array([c.fc.loadings(np.exp(D.lnS(x * x, j=self.j)), a["grid"], a["v"]) for x in sC])
            np.savez(fn, E=E, C=C)
        z = np.load(fn); self.E, self.C, self.D = CubicSpline(sE, z["E"]), CubicSpline(sC, z["C"]), D
        self.eps = np.random.default_rng(97_600 + 100 * i + s - 100).standard_normal(40) * a["se"]
        self.x0 = [(self.j[0], self.j[1]), (1.5 * self.j[0], self.j[1])] if jumps else [(0., -.05), (.5, -.05)]

    def quotes(self, q):
        g = self.a["grid"]; self.ivn = np.array([c.bs_iv(p, k) for p, k in zip(q, g)]) + self.eps
        m = np.array([c.cg.bs(k[1], k[0], v, k[2]) for k, v in zip(g, self.ivn)]); w = np.array([1 / (c.cg.bs_vega(k[1], k[0], v) * self.a["se"]) for k, v in zip(g, self.ivn)])
        return m, w

    def pick(self, spl, sT, nu=0): return spl(sT, nu)[IT, N40]

    def recap(self, sT, lam, mu):
        out = np.empty(40)
        for t, T in enumerate(MATS):
            k = slice(8 * t, 8 * t + 8); out[k] = c.fc.loadings(np.exp(self.D.lnS(sT[t] ** 2, j=(lam, mu, self.j[2]))), self.a["grid"], self.a["v"], [T])[k]
        return out

    def useful(self, m, w, keep=None):
        """Information on h left after fitting one sigma per maturity at h = 0 (part A; does not use h_hat)."""
        S = np.linspace(.5, self.hi, 1401) * self.a["v"]; E, dE, X = self.E(S), self.E(S, 1), TV * self.C(S); I = 0.
        for t in range(5):
            k = np.arange(8 * t, 8 * t + 8); k = k if keep is None else k[np.isin(k, keep)]
            n = ((w[k] * (m[k] - E[:, k])) ** 2).sum(1).argmin(); x, d = w[k] * X[n, k], w[k] * dE[n, k]; I += max(x @ x - (x @ d) ** 2 / (d @ d), 0.)
        return I


def solve(desks, mw, free, ratio, x0):
    q = 7 if free else 5

    def res(x):
        r = []
        for n, (d, (m, w)) in enumerate(zip(desks, mw)):
            y = x[1 + n * q:1 + (n + 1) * q]; sT = y[:5] * d.a["v"]; e = d.pick(d.E, sT)
            if free: e = e + c.merton(d.a, sT[IT], y[5], y[6]) - c.merton(d.a, sT[IT], *d.j[:2])
            r.append(w * (m - e - x[0] * TV * d.pick(d.C, sT) * ratio[n]))
        return np.concatenate(r)
    ex = lambda v: v if free else []
    lo = np.r_[0., np.concatenate([[.5] * 5 + ex([0., -.4]) for d in desks])]; hi = np.r_[c.HMAX, np.concatenate([[d.hi] * 5 + ex([3., .2]) for d in desks])]
    sc = np.r_[.05, np.tile([.05] * 5 + ex([.2, .03]), len(desks))]
    b = min((least_squares(res, np.clip(x, lo + 1e-6, hi - 1e-6), bounds=(lo, hi), x_scale=sc, xtol=1e-10, ftol=1e-10) for x in x0), key=lambda r: r.cost)
    return b.x, b.cost, int(((b.x[1:] - lo[1:] < 1e-4) | (hi[1:] - b.x[1:] < 1e-4)).any())


def fit(desks, mw):
    one = [np.ones(40)] * len(desks)
    s0 = lambda f: np.concatenate([[d.ivn[8 * t + 4] / d.a["v"] * f for t in range(5)] for d in desks])
    pf, cf, ef = solve(desks, mw, False, one, [np.r_[.05, s0(.75)], np.r_[.3, s0(.65)]])
    st = lambda n: np.r_[pf[0], np.concatenate([np.r_[pf[1 + 5 * k:6 + 5 * k], d.x0[n]] for k, d in enumerate(desks)])]
    ratio, h = one, None
    for it in range(4):
        x, k, e = solve(desks, mw, True, ratio, [st(0), st(1)] if it == 0 else [x, st(0)])
        if h is not None and abs(x[0] - h) < .001 or it == 3: break
        h = x[0]; ratio = []
        for n, d in enumerate(desks):
            y = x[1 + 7 * n:8 + 7 * n]; sT = y[:5] * d.a["v"]; ratio.append(d.recap(sT, y[5], y[6]) / d.pick(d.C, sT))
    return (pf, cf, ef), (x, k, e, it)


def market(i, law, h):
    if law == "bs": return np.array([c.cg.bs(K, T, c.A[i]["sT"][MATS.index(T)], o) for T, K, o in c.A[i]["grid"]])
    k = MK[(MK.asset == i) & (MK.law == law)]; return k.EH.values + h * TV * k.cap.values


def run(seeds):
    hd = lambda I: (Z5 + Z20) * KINF / np.sqrt(I) if I > 1e-9 else np.inf
    for s in seeds:
        fn = f"{OUT}/fit_{s}.csv"
        if os.path.exists(fn): continue
        rows = []; D = {k: [Desk(i, s, k) for i in (1, 2, 3)] for k in ("jumps", "nojumps")}
        for case, (law, h, kind) in CASES.items():
            ds = D[kind]; mw = [d.quotes(market(d.i, law, h)) for d in ds]; I = sum(d.useful(*q) for d, q in zip(ds, mw)); (p, cp, ep), (x, cl, el, it) = fit(ds, mw)
            rows.append([case, s, h, I, hd(I), p[0], x[0], cp, cl, ep, el, it, *[v for n in range(3) for v in p[1 + 5 * n:6 + 5 * n] * ds[n].a["v"]], *[v for n in range(3) for v in np.r_[x[1 + 7 * n:6 + 7 * n] * ds[n].a["v"], x[6 + 7 * n:8 + 7 * n]]]])
        if s >= 120:
            d = Desk(4, s, "jumps"); m, w = d.quotes(market(4, "desk", .12)); I = d.useful(m, w, np.arange(4, 40, 8)); rows.append(["E8", s, .12, I, hd(I)] + [np.nan] * (len(rows[0]) - 5))
        cols = "case seed h_true useful_info h_det h_PF h_PL cost_PF cost_PL edge_PF edge_PL iters".split() + [f"PF_s{a}_{t}" for a in (1, 2, 3) for t in range(5)] + [f"PL_{n}{a}" for a in (1, 2, 3) for n in ("s0_", "s1_", "s2_", "s3_", "s4_", "lam", "mu")]
        pd.DataFrame(rows, columns=cols).to_csv(fn, index=False); print("fit", s, flush=True)


def verdict():
    if os.path.exists(f"{OUT}/fit_139.csv"): pd.concat([pd.read_csv(f"{OUT}/fit_{s}.csv") for s in range(100, 140)]).to_csv("results_stage0_fit.csv", index=False)
    d = pd.read_csv("results_stage0_fit.csv"); assert sorted(d.seed.unique()) == list(range(100, 140))
    k = d[(d.case == "E2") & (d.seed < 120)]; assert len(k) == 20
    sP, sL = k.h_PF.std(ddof=1), k.h_PL.std(ddof=1); dc = np.sort(abs(k.h_PF - k.h_PL))[-2]; cc = np.sort(k.cost_PL)[-2]
    d["evaluable"] = d.h_det <= HREF; ch = (d.h_PF - Z5 * sP > 0) & (d.h_PL - Z5 * sL > 0); no = (d.h_PF + Z5 * sP < HMIN) & (d.h_PL + Z5 * sL < HMIN)
    d["outcome"] = np.where(~d.evaluable, "not evaluable", np.where(ch, "charge", np.where(no, "no material charge", "unresolved")))
    d["warning"] = d.evaluable & ((abs(d.h_PF - d.h_PL) > dc) | (d.cost_PL > cc)); e = d[d.seed >= 120]; rows = []
    for x, g in e.groupby("case"):
        n = g.outcome.value_counts(); q = lambda v: v.quantile(.75) - v.quantile(.25)
        rows.append([x, g.h_true.iloc[0], *[int(n.get(o, 0)) for o in ("not evaluable", "charge", "no material charge", "unresolved")], int(g.warning.sum()), g.h_det.median(), g.h_det.max(), g.h_PF.median(), q(g.h_PF), g.h_PL.median(), q(g.h_PL), g.cost_PF.median(), g.cost_PL.median(), int(g.edge_PF.sum()) if x != "E8" else 0, int(g.edge_PL.sum()) if x != "E8" else 0])
    T = pd.DataFrame(rows, columns="case h_true n_not_evaluable n_charge n_no_material n_unresolved n_warning h_det_med h_det_max PF_med PF_iqr PL_med PL_iqr cost_PF cost_PL edge_PF edge_PL".split()).set_index("case")
    R = {"1 no false charge (E1, E4, E6 <= 3/20)": all(T.n_charge[x] <= 3 for x in ("E1", "E4", "E6")), "2 detects (E2, E3 >= 16/20)": all(T.n_charge[x] >= 16 for x in ("E2", "E3")),
         "3 not evaluable (E8 20/20)": T.n_not_evaluable["E8"] == 20, "4 warning (E2 <= 3, E5 and E7 >= 16)": T.n_warning["E2"] <= 3 and T.n_warning["E5"] >= 16 and T.n_warning["E7"] >= 16}
    T.to_csv("results_stage0_summary.csv"); pd.Series(R, name="met").rename_axis("rule").to_csv("results_stage0_verdict.csv")
    pd.Series({"sd_PF": sP, "sd_PL": sL, "gap_threshold": dc, "cost_PL_threshold": cc}, name="value").rename_axis("quantity").to_csv("results_stage0_calibration.csv")
    print("calibration", dict(sd_PF=sP, sd_PL=sL, gap=dc, cost=cc)); print(T.round(4).to_string()); print(pd.Series(R).to_string())


MK = pd.read_csv(os.path.join(os.path.dirname(os.path.abspath(__file__)), "results_common_h_market.csv"))
if __name__ == "__main__":
    if sys.argv[1] == "run": u, v = map(int, sys.argv[2].split("-")); run(range(u, v + 1))
    else: verdict()
