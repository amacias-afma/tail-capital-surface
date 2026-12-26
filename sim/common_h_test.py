"""One charge h common to several underlyings. Design approved before running: projects/tail-capital-common-h-test-design.md.
Usage: python3 common_h_test.py market | grids a s0-s1 | fit s0-s1 | verdict
Build first: gcc -O3 -march=native -ffast-math -shared -fPIC fastcf.c -o /tmp/fastcf.so -lm. Run time: about 3 h on two cores."""
import os
import sys
import numpy as np
import pandas as pd
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq, least_squares
from scipy.special import gammaln, ndtr
from scipy.stats import poisson
import calibrate_hmc_grid as cg
import fastcap as fc

R, S0, DT, MATS, ZS = cg.R, cg.S0, cg.DT, cg.MATS, cg.ZS
NT = np.round(np.array(MATS) / DT).astype(int); H0, HMAX = .12, .5
A = {1: dict(sT=[.12, .13, .14, .15, .16], j=(.5, -.12, .10), v=.20, drift=.08, p=.6),
     2: dict(sT=[.30, .285, .27, .25, .235], j=(1., -.06, .15), v=.30, drift=.08, p=.6),
     3: dict(sT=[.08] * 5, j=(.8, 0., .04), v=.10, drift=.04, p=.5),
     4: dict(sT=[.20] * 5, j=(.7, -.08, .12), v=.24, drift=None, p=None)}
for a in A.values():
    a["grid"] = [(T, S0 * np.exp(R * T + z * a["v"] * np.sqrt(T)), z >= 0) for T in MATS for z in ZS]
    a["sE"] = a["v"] * np.linspace(.5, 1.2, 29); a["sC"] = a["v"] * np.linspace(.5, 1.2, 8); a["se"] = .015 * a["v"]
TV = np.repeat(MATS, 8); IT = np.repeat(np.arange(5), 8); TMP = "/home/claude/common_h"; os.makedirs(TMP, exist_ok=True)


def esscher(a):
    lam, m, d = a["j"]; s = a["sT"][3]
    b = a["drift"] - .5 * s * s - lam * (np.exp(m + .5 * d * d) - 1)
    psi = lambda u: u * b + .5 * s * s * u * u + lam * (np.exp(u * m + .5 * u * u * d * d) - 1)
    th = brentq(lambda t: psi(t + 1) - psi(t) - R, -20, 20)
    return lam * np.exp(th * m + .5 * th * th * d * d), m + th * d * d, d


def kou(a):
    _, m, d = a["j"]; p = a["p"]; eta = d / np.sqrt(2 - (1 - 2 * p) ** 2)
    return p, eta, m - (1 - 2 * p) * eta


_n = np.arange(45)[None]; _lf = gammaln(_n + 1)


def merton(a, sig, lam, mu):
    """Vector of 40 Merton prices, sig per option."""
    d = a["j"][2]; K = np.array([g[1] for g in a["grid"]])[:, None]; call = np.array([g[2] for g in a["grid"]]); T = TV[:, None]
    k = np.exp(mu + d * d / 2) - 1; lp = max(lam, 1e-12) * (1 + k); sn = np.sqrt(sig[:, None] ** 2 + _n * d * d / T); rn = R - lam * k + _n * np.log(1 + k) / T
    w = np.exp(-lp * T + _n * np.log(lp * T) - _lf); q = sn * np.sqrt(T); d1 = (np.log(S0 / K) + (rn + sn ** 2 / 2) * T) / q
    c = (w * (S0 * ndtr(d1) - K * np.exp(-rn * T) * ndtr(d1 - q))).sum(1)
    return np.where(call, c, c - S0 + K[:, 0] * np.exp(-R * TV))


class Draws:
    def __init__(self, seed, M=20_000):
        g = np.random.default_rng(seed); n = NT[-1]
        self.Z = g.standard_normal((M, n)); self.U = g.random((M, n)); self.Xi = g.standard_normal((M, n)); self.g = g; self.W = np.cumsum(self.Z, 1) * np.sqrt(DT); self._N = {}

    def counts(self, lam):
        """Poisson counts by inversion, equal to scipy.stats.poisson.ppf(U, lam DT)."""
        N = np.zeros_like(self.U); q = p = np.exp(-lam * DT); n = 0
        while (w := self.U > q).any():
            N += w; n += 1; p *= lam * DT / n; q += p
        return N

    def lnS(self, var, j=None, k=None):
        """var: per-step variance rate (scalar or vector). j = (lam, mu, delta) Merton; k = (lam, p, eta, c) Kou."""
        if j and np.ndim(var) == 0:
            lam, mu, d = j; kap = np.exp(mu + d * d / 2) - 1
            if self._N.get("j") != j:
                N = self.counts(lam); self._N = {"j": j, "x": np.cumsum(mu * N + d * np.sqrt(N) * self.Xi, 1)}
            y = np.empty((len(self.Z), NT[-1] + 1)); y[:, 0] = np.log(S0)
            y[:, 1:] = np.log(S0) + (R - lam * kap - var / 2) * DT * np.arange(1, NT[-1] + 1) + np.sqrt(var) * self.W + self._N["x"]
            return y
        lam = (j or k)[0]; N = self.counts(lam)
        if j:
            _, mu, d = j; kap = np.exp(mu + d * d / 2) - 1; J = mu * N + d * np.sqrt(N) * self.Xi
        else:
            _, p, eta, c = k; kap = np.exp(c) * (p / (1 + eta) + (1 - p) / (1 - eta)) - 1; J = np.zeros_like(N)
            for r in range(1, int(N.max()) + 1):
                w = np.nonzero(N >= r); x = eta * self.g.exponential(size=len(w[0])); J[w] += c + np.where(self.g.random(len(x)) < p, -x, x)
        v = np.broadcast_to(var, NT[-1:])
        x = (R - lam * kap - v / 2) * DT + np.sqrt(v * DT) * self.Z + J
        return np.log(S0) + np.concatenate([np.zeros((len(x), 1)), np.cumsum(x, 1)], 1)


def fwd(sT):
    tot = np.array(sT) ** 2 * MATS; f = np.diff(np.r_[0, tot]) / np.diff(np.r_[0, MATS]); assert (f > 0).all()
    return np.repeat(f, np.diff(np.r_[0, NT]))


def cf_price(a, lam, cfJ):
    """European prices by the Lewis integral; cfJ(u) is the characteristic function of one log jump."""
    x, w = np.polynomial.legendre.leggauss(200); ed = np.linspace(0, 400, 201); h = np.diff(ed)[:, None] / 2
    u = (ed[:-1, None] + h + h * x).ravel(); w = (h * w).ravel(); z = u - .5j; kap = cfJ(-1j).real - 1; out = []
    for t, T in enumerate(MATS):
        v = a["sT"][t] ** 2; phi = np.exp(1j * z * (-lam * kap - v / 2) * T - z * z * v * T / 2 + lam * T * (cfJ(z) - 1))
        for _, K, call in a["grid"][8 * t:8 * t + 8]:
            D = K * np.exp(-R * T); c = S0 - np.sqrt(S0 * D) / np.pi * (w * (np.exp(1j * u * np.log(S0 / D)) * phi).real / (u * u + .25)).sum()
            out.append(c if call else c - S0 + D)
    return np.array(out)


def kou_price(a, lam, p, eta, c):
    return cf_price(a, lam, lambda u: np.exp(1j * u * c) * (p / (1 + 1j * u * eta) + (1 - p) / (1 - 1j * u * eta)))


def market():
    rows = []
    for i, a in A.items():
        sT = np.array(a["sT"])[IT]
        for law in ("desk", "esscher", "kou") if i < 4 else ("desk",):
            D = Draws(424_243 + i, 68_000)
            if law == "kou":
                k = (a["j"][0], *kou(a)); L = D.lnS(fwd(a["sT"]), k=k); E = kou_price(a, *k)
            else:
                j = a["j"] if law == "desk" else esscher(a); L = D.lnS(fwd(a["sT"]), j=j); E = merton(a, sT, j[0], j[1])
            chk = np.exp(L[:, NT] - R * np.array(MATS)).mean(0) / S0 - 1
            cap = fc.loadings(np.exp(L), a["grid"], a["v"]); print(i, law, "martingale err", np.round(chk, 4), k if law == "kou" else np.round(j, 4), flush=True)
            rows += [[i, law, *g, E[n], cap[n]] for n, g in enumerate(a["grid"])]
    pd.DataFrame(rows, columns="asset law T K call EH cap".split()).to_csv("results_common_h_market.csv", index=False)


def grids(i, seeds):
    a = A[i]
    for s in seeds:
        fn = f"{TMP}/grid_{i}_{s}.npz"
        if os.path.exists(fn): continue
        D = Draws(96_000 + 100 * i + s)
        E = np.array([fc.crossfit(D.lnS(x * x, j=a["j"]), a["grid"]) for x in a["sE"]])
        C = np.array([fc.loadings(np.exp(D.lnS(x * x, j=a["j"])), a["grid"], a["v"]) for x in a["sC"]])
        np.savez(fn, E=E, C=C); print("grid", i, s, flush=True)


def bs_iv(p, g):
    try: return cg.bs_iv(p, g[1], g[0], g[2])
    except ValueError: return np.nan


SC = {"S1": ({1: "desk", 2: "desk", 3: "desk"}, {1: H0, 2: H0, 3: H0}), "S2": ({1: "desk", 2: "desk", 3: "desk"}, {1: H0, 2: .24, 3: H0}),
      "S3": ({1: "esscher", 2: "desk", 3: "desk"}, {1: H0, 2: H0, 3: H0}), "S4": ({1: "esscher", 2: "esscher", 3: "esscher"}, {1: H0, 2: H0, 3: H0}),
      "S5": ({1: "kou", 2: "kou", 3: "kou"}, {1: H0, 2: H0, 3: H0}), "S6": ({1: "esscher", 2: "esscher", 3: "esscher"}, {1: 0., 2: 0., 3: 0.})}


class Desk:
    def __init__(self, i, s):
        self.a, self.i, self.s = A[i], i, s; z = np.load(f"{TMP}/grid_{i}_{s}.npz")
        self.E, self.C = CubicSpline(self.a["sE"], z["E"]), CubicSpline(self.a["sC"], z["C"]); self.D = None
        self.eps = np.random.default_rng(96_500 + 100 * i + s).standard_normal(40) * self.a["se"]

    def quotes(self, E, cap, h):
        g = self.a["grid"]; iv = np.array([bs_iv(p, q) for p, q in zip(E + h * TV * cap, g)]); self.ivn = iv + self.eps
        m = np.array([cg.bs(q[1], q[0], v, q[2]) for q, v in zip(g, self.ivn)]); w = np.array([1 / (cg.bs_vega(q[1], q[0], v) * self.a["se"]) for q, v in zip(g, self.ivn)])
        return m, w

    def pick(self, spl, sT, nu=0): return spl(sT, nu)[IT, np.arange(40)]

    def recap(self, sT, lam, mu):
        if self.D is None: self.D = Draws(96_000 + 100 * self.i + self.s)
        out = np.empty(40)
        for t, T in enumerate(MATS):
            c = fc.loadings(np.exp(self.D.lnS(sT[t] ** 2, j=(lam, mu, self.a["j"][2]))), self.a["grid"], self.a["v"], [T]); out[8 * t:8 * t + 8] = c[8 * t:8 * t + 8]
        return out


def solve(desks, mw, free, ratio, x0):
    """Joint bounded least squares; x = [h, per asset: 5 sigma/v (, lam, mu)]."""
    q = 7 if free else 5

    def res(x):
        r = []
        for n, (d, (m, w)) in enumerate(zip(desks, mw)):
            y = x[1 + n * q:1 + (n + 1) * q]; sT = y[:5] * d.a["v"]; e = d.pick(d.E, sT)
            if free: e = e + merton(d.a, sT[IT], y[5], y[6]) - merton(d.a, sT[IT], *d.a["j"][:2])
            r.append(w * (m - e - x[0] * TV * d.pick(d.C, sT) * ratio[n]))
        return np.concatenate(r)
    lo = np.r_[0., np.tile([.5] * 5 + ([0., -.4] if free else []), len(desks))]; hi = np.r_[HMAX, np.tile([1.2] * 5 + ([3., .2] if free else []), len(desks))]
    best = min((least_squares(res, np.clip(x, lo + 1e-6, hi - 1e-6), bounds=(lo, hi), x_scale=np.r_[.05, np.tile([.05] * 5 + ([.2, .03] if free else []), len(desks))], xtol=1e-10, ftol=1e-10) for x in x0), key=lambda r: r.cost)
    x = best.x; edge = int(((x[1:] - lo[1:] < 1e-4) | (hi[1:] - x[1:] < 1e-4)).any())
    return x, best.cost, edge


def fit(desks, mw):
    n = len(desks); one = [np.ones(40)] * n
    s0 = lambda f: np.concatenate([np.r_[np.interp(MATS, MATS, [d.ivn[8 * t + 4] / d.a["v"] for t in range(5)]) * f] for d in desks])
    pf, cf, ef = solve(desks, mw, False, one, [np.r_[.05, s0(.75)], np.r_[.3, s0(.65)]])
    st = lambda f: np.r_[pf[0], np.concatenate([np.r_[pf[1 + 5 * k:6 + 5 * k], d.a["j"][0] * f, d.a["j"][1]] for k, d in enumerate(desks)])]
    ratio, h = one, None
    for it in range(4):
        x, c, e = solve(desks, mw, True, ratio, [st(1.), st(1.5)] if it == 0 else [x, st(1.)])
        if h is not None and abs(x[0] - h) < .001 or it == 3: break
        h = x[0]; ratio = []
        for k, d in enumerate(desks):
            y = x[1 + 7 * k:8 + 7 * k]; sT = y[:5] * d.a["v"]; ratio.append(d.recap(sT, y[5], y[6]) / d.pick(d.C, sT))
    return (pf, cf, ef), (x, c, e, it)


def fits(seeds):
    mk = pd.read_csv("results_common_h_market.csv"); g = lambda i, law: mk[(mk.asset == i) & (mk.law == law)]
    for s in seeds:
        if os.path.exists(f"results_common_h_fit_{s}.csv"): continue
        D = {i: Desk(i, s) for i in A}; rows = []; ext = []; memo = {}
        for sc, (law, hh) in SC.items():
            mw = {i: D[i].quotes(g(i, law[i]).EH.values, g(i, law[i]).cap.values, hh[i]) for i in (1, 2, 3)}; ivn1 = D[1].ivn.copy()
            for who in ((1,), (2,), (3,), (1, 2, 3)):
                key = tuple((i, law[i], hh[i]) for i in who)
                if key not in memo: memo[key] = fit([D[i] for i in who], [mw[i] for i in who])
                (p, cp, ep), (x, c, e, it) = memo[key]; nm = "pool" if len(who) > 1 else f"A{who[0]}"
                rows.append([s, sc, nm, "PF", p[0], cp, ep, 0] + [np.nan] * 6)
                lm = {i: (x[6 + 7 * k], x[7 + 7 * k]) for k, i in enumerate(who)}
                rows.append([s, sc, nm, "PL", x[0], c, e, it] + [v for i in (1, 2, 3) for v in lm.get(i, (np.nan, np.nan))])
                if sc == "S1" and nm == "pool": hb = p[0]
            if sc == "S1":
                d = D[4]; k = g(4, "desk"); E, cap = k.EH.values, k.cap.values; m, _ = d.quotes(E, cap, H0); G = d.a["grid"]
                tru = np.array([bs_iv(v, q) for v, q in zip(E + H0 * TV * cap, G)]); at = np.arange(4, 40, 8); hid = np.setdiff1d(np.arange(40), at)
                for nm, h in (("h_common", hb), ("no_charge", 0.)):
                    sT = np.array([brentq(lambda y: d.E(y)[b] + h * TV[b] * d.C(y)[b] - m[b], d.a["sE"][0], d.a["sE"][-1]) for b in at])
                    iv = np.array([bs_iv(v, q) for v, q in zip(d.pick(d.E, sT) + h * TV * d.pick(d.C, sT), G)]); ext.append([s, nm, 100 * np.nanmedian(abs(iv - tru)[hid]), int(np.isnan(iv[hid]).sum())])
                ext.append([s, "flat_iv", 100 * np.median(abs(d.ivn[at][IT] - tru)[hid]), 0])
                ext.append([s, "smile_A1", 100 * np.median(abs(d.ivn[at][IT] * ivn1 / ivn1[at][IT] - tru)[hid]), 0])
        pd.DataFrame(ext, columns="seed method med_abs_err_pts n_nan".split()).to_csv(f"results_common_h_ext_{s}.csv", index=False)
        pd.DataFrame(rows, columns="seed scenario who reading h cost edge iters lam1 mu1 lam2 mu2 lam3 mu3".split()).to_csv(f"results_common_h_fit_{s}.csv", index=False); print("fit", s, flush=True)


def verdict():
    """Fixed rules. Evaluation seeds 20-39; variances and threshold of Q from seeds 0-19 in S1, per reading."""
    if os.path.exists("results_common_h_fit_0.csv"):
        for n in ("fit", "ext"): pd.concat([pd.read_csv(f"results_common_h_{n}_{s}.csv") for s in range(40)]).to_csv(f"results_common_h_{n}.csv", index=False)
    d, x = pd.read_csv("results_common_h_fit.csv"), pd.read_csv("results_common_h_ext.csv"); assert sorted(d.seed.unique()) == list(range(40))
    iqr = lambda v: np.subtract(*np.percentile(v, [75, 25])); tr = {"S6": 0.}; out = []; ev = d[d.seed >= 20]
    for (sc, rd, w), g in ev.groupby(["scenario", "reading", "who"]):
        t = .24 if sc == "S2" and w == "A2" else tr.get(sc, H0); h = g.h
        out.append([sc, rd, w, t, h.median(), (h - t).abs().median(), iqr(h), int((h - t).abs().median() < .02 and iqr(h) < .03), int((h <= .02).sum()), g.cost.median(), int(g.edge.sum())])
    T = pd.DataFrame(out, columns="scenario reading who h_true h_med abs_err_med iqr recovers n_h_le_002 cost_med n_edge".split()); q = []
    for rd in ("PF", "PL"):
        P = d[(d.reading == rd) & (d.who != "pool")].pivot_table(index=["scenario", "seed"], columns="who", values="h"); v = P.loc["S1"].loc[0:19].var(ddof=1)
        hb = (P / v).sum(axis=1) / (1 / v).sum(); Q = ((P.sub(hb, axis=0)) ** 2 / v).sum(axis=1); cut = np.sort(Q.loc["S1"].loc[0:19])[-2]
        q += [[rd, sc, cut, int((Q.loc[sc].loc[20:39] > cut).sum()), Q.loc[sc].loc[20:39].median()] for sc in SC]
    Q = pd.DataFrame(q, columns="reading scenario threshold n_reject_of_20 Q_med".split()); e = x[x.seed >= 20].pivot(index="seed", columns="method", values="med_abs_err_pts")
    X = pd.DataFrame([[m, e[m].median(), iqr(e[m]), int((e.h_common < e[m]).sum()) if m != "h_common" else np.nan] for m in e], columns="method err_med iqr n_h_common_better".split())
    L = ev[(ev.reading == "PL") & (ev.scenario == "S1")]; J = [[i, p, iqr(L[L.who == f"A{i}"][f"{p}{i}"]), iqr(L[L.who == "pool"][f"{p}{i}"]), L[L.who == "pool"][f"{p}{i}"].median(), A[i]["j"][0 if p == "lam" else 1]] for i in (1, 2, 3) for p in ("lam", "mu")]
    J = pd.DataFrame(J, columns="asset param iqr_own iqr_common med_common truth".split())
    for n, t in (("summary", T), ("Q", Q), ("extension", X), ("jumps", J)): t.to_csv(f"results_common_h_{n}.csv", index=False); print(t.round(4).to_string(index=False), "\n")
    g = lambda sc, rd, w="pool": T[(T.scenario == sc) & (T.reading == rd) & (T.who == w)].iloc[0]; n = lambda rd, sc: int(Q[(Q.reading == rd) & (Q.scenario == sc)].n_reject_of_20.iloc[0])
    res = {"1 pooling (PF,S1)": bool(g("S1", "PF").recovers) and g("S1", "PF").iqr < min(g("S1", "PF", f"A{i}").iqr for i in (1, 2, 3)), "2 comparing (PF)": n("PF", "S1") <= 3 and n("PF", "S2") >= 16, "2b detects S3 (PF)": n("PF", "S3") >= 16,
           "PL corrects P (S1,S3,S4)": all(g(s, "PL").recovers for s in ("S1", "S3", "S4")), "PL invents no capital (S6)": g("S6", "PL").n_h_le_002 >= 16, "PL robust outside family (S5)": bool(g("S5", "PL").recovers), "4 extension": bool((X.n_h_common_better.dropna() >= 16).all())}
    pd.Series(res, name="met").rename_axis("rule").to_csv("results_common_h_verdict.csv"); print(pd.Series(res).to_string())


if __name__ == "__main__":
    c = sys.argv[1]; rg = lambda x: range(int(x.split("-")[0]), int(x.split("-")[1]) + 1)
    if c == "market": market()
    elif c == "grids": grids(int(sys.argv[2]), rg(sys.argv[3]))
    elif c == "fit": fits(rg(sys.argv[2]))
    elif c == "verdict": verdict()
