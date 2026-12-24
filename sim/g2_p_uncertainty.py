"""G2: does h_hat survive the uncertainty of P?  Design: projects/tail-capital-g2-p-uncertainty-design.md
(written 2026-12-13, before any run). Code written 2026-12-15 23:30, before the first run.

DESIGN (copied from the design doc)
  True P: daily GJR-GARCH(1,1) as G1 (omega 2e-6, alpha 0.02, gamma 0.15, beta 0.88; t(7) pool of 1e6;
  exact conditional martingale compensation; r = 3%).
  Capital market: E^P[H] true (MC, 400,000 paths) + h T Cap*_true, h = 0.12, Cap*_true with the true P in a
  high-precision run (8,000 LP fit, 60,000 test). Null market: same with h = 0.
  Grid: 5 maturities x 8 OTM strikes, dt = 1/252. Signal size (IV difference capital vs null) reported first.
  Method per seed: 10-year (2,520 d) and 30-year (7,560 d) histories. GJR-GARCH-t by ML (arch); standardised
  residuals = FHS pool; h0 = one-step forecast. B = 10 parameter vectors from the asymptotic normal (arch
  covariance), restricted to the stationary region. For each vector: FHS paths with the same draws; joint
  calibration (c, h) as validate_tail_capital.py (E[H] by 1-D-basis HMC; Cap* by ES LP with basis constant +
  BS deltas at 12/20/32% + delta at the path's conditional vol; spline in c; variable projection; h >= 0).
  Set of h per seed = [q5, q95] of the B values; also h at the point estimate. Oracle once per seed: true P.
  5 seeds per history length and market.

DECISION RULES (fixed 2026-12-13), per history length, h = 0.12 market:
  informative  : in >= 4 of 5 seeds q5 > 0 and q95 - q5 < 0.10
  coverage     : 0.12 in [q5, q95] in >= 4 of 5 seeds (else flagged biased)
  null market  : the set excludes 0 (q5 > 0) in <= 1 of 5 seeds
  Reading: all three with 10y -> real data with standard history; only with 30y -> real data requiring long
  history; neither -> theory + synthetic validation, practical use conditional on the desk's P. No rescue specs.

IMPLEMENTATION CHOICES NOT FIXED BY THE DESIGN (fixed here, before the first run)
  1. Histories are nested: one 7,560-day history per seed; the 10-year history is its last 2,520 days. So the
     market (which depends on h0_true at the end of the history) is the same for both lengths.
  2. Parameter draws: (omega, alpha, gamma, beta) from N(theta_hat, Cov_hat) in arch units, rejection-sampled
     on omega > 0, alpha >= 0, alpha + gamma >= 0, beta >= 0, alpha + gamma/2 + beta < 1. The pool is NOT
     re-sampled (design limitation). h0 for each vector is recomputed by filtering the history with that vector
     (the initial variance of the filter = sample variance of the history).
  3. Paths: M = 20,000 FHS paths, the first 8,000 fit the ES LP, the remaining 12,000 measure Cap out of sample
     (as validate_tail_capital.py). Same draw indices for all B vectors and both markets within a seed/length.
  4. Scale c: bounded Brent on [0.6, 1.6] (G1 bounds); Cap spline on c in {0.6, 0.8, 1.0, 1.2, 1.4, 1.6};
     E[H](c) exact HMC (cached). at_bound flag if c_hat within 1e-3 of an end.
  5. Oracle: true parameters, true t(7) pool, true h0, same draw-index scheme, same calibration.
  6. Weights 1/vega^2 at each market's implied vol.
Seeds: 41000 + s, s = 0..4.  Disclosure: specifications evaluated = 2 lengths x 2 markets x 1 family = 4.
"""
import csv
import sys
import time
import numpy as np
from scipy.optimize import minimize_scalar
from scipy.interpolate import CubicSpline
from scipy.special import ndtr
from arch import arch_model
import calibrate_hmc_grid as cg
import validate_tail_capital as vt
import g1_gjr_fhs as g1

R, S0, DT, GRID, MATS = g1.R, g1.S0, g1.DT, g1.GRID, g1.MATS
TRUE = g1.TRUE
H_TRUE, B, M, NTRAIN = 0.12, 10, 20_000, 8_000
NLONG, NSHORT = 7560, 2520
CGRID = np.array([0.6, 0.8, 1.0, 1.2, 1.4, 1.6])
NMAX = int(round(max(MATS) / DT))
TVEC = np.array([g[0] for g in GRID])
vt.DT = DT  # capital() uses module DT for step counts


def capital(S, H, ntrain, c):
    """Out-of-sample Cap* per option; basis: const + BS deltas 12/20/32% + delta at conditional vol."""
    t = np.arange(S.shape[1]) * DT
    X = S * np.exp(-R * t)[None, :]
    caps = np.empty(len(GRID))
    for i, (T, K, call) in enumerate(GRID):
        nT = int(round(T / DT))
        dX = np.diff(X[:, : nT + 1], axis=1)
        tau = (T - t[:nT])[None, :]
        Sk = S[:, :nT]
        cols = [dX.sum(1)]
        svs = [np.full((1, 1), s) for s in vt.SVOLS] + [c * np.sqrt(H[:, :nT] / DT)]
        for s in svs:
            d1 = (np.log(Sk / K) + (R + 0.5 * s * s) * tau) / (s * np.sqrt(tau))
            cols.append((ndtr(d1) * dX).sum(1))
        G = np.column_stack(cols)
        Hp = np.exp(-R * T) * (np.maximum(S[:, nT] - K, 0) if call else np.maximum(K - S[:, nT], 0))
        a = vt.es_lp(G[:ntrain], Hp[:ntrain])
        L = Hp[ntrain:] - G[ntrain:] @ a
        caps[i] = vt.es(L) - L.mean()
    return caps


def hmc_fast(S):
    """Same estimator as g1.hmc_prices(two_d=False), solved by normal equations (checked equal on 16-12)."""
    t = np.arange(S.shape[1]) * DT
    X = S * np.exp(-R * t)[None, :]
    out = np.empty(len(GRID))
    for T in MATS:
        idx = [i for i, g in enumerate(GRID) if g[0] == T]
        nT = int(round(T / DT))
        V = np.column_stack([np.exp(-R * T) * (np.maximum(S[:, nT] - GRID[i][1], 0) if GRID[i][2]
                             else np.maximum(GRID[i][1] - S[:, nT], 0)) for i in idx])
        for k in range(nT - 1, -1, -1):
            dX = (X[:, k + 1] - X[:, k])[:, None]
            if k == 0:
                A = np.hstack([np.ones_like(dX), dX])
                out[idx] = np.linalg.solve(A.T @ A, A.T @ V)[0]
                break
            Bk = g1.basis2(np.log(X[:, k]), None, False)
            A = np.hstack([Bk, Bk * dX])
            coef = np.linalg.solve(A.T @ A, A.T @ V)
            V = Bk @ coef[: Bk.shape[1]]
    return out


def filter_h0(r, p):
    h = np.var(r)
    for x in r:
        z2 = x * x / h
        h = p["omega"] + (p["alpha"] + p["gamma"] * (x < 0)) * h * z2 + p["beta"] * h
    return h


def stationary(p):
    return p["omega"] > 0 and p["alpha"] >= 0 and p["alpha"] + p["gamma"] >= 0 and p["beta"] >= 0 \
        and p["alpha"] + p["gamma"] / 2 + p["beta"] < 1


def to_p(v):
    return dict(omega=v[0] / 1e4, alpha=v[1], gamma=v[2], beta=v[3])


class Setup:
    """Everything that depends on the P-vector only (not on the market): E[H](c) and the Cap spline."""

    def __init__(self, z, p, h0, mgf):
        self.z, self.p, self.h0, self.mgf, self.cache = z, p, h0, mgf, {}
        caps = []
        for c in CGRID:
            S, H = g1.forward_paths(z, p, h0, c, mgf, keep_h=True)
            caps.append(capital(S, H, NTRAIN, c))
        self.spl = CubicSpline(CGRID, np.array(caps), axis=0)

    def EH(self, c):
        if c not in self.cache:
            S, _ = g1.forward_paths(self.z, self.p, self.h0, c, self.mgf)
            self.cache[c] = hmc_fast(S)
        return self.cache[c]

    def fit(self, mkt, w):
        memo = {}

        def parts(c):
            if c not in memo:
                EH = self.EH(c); x = TVEC * self.spl(c); r = mkt - EH
                h = max(0.0, np.sum(w * r * x) / np.sum(w * x * x))
                memo[c] = (EH, x, h, np.sum(w * (r - h * x) ** 2))
            return memo[c]

        res = minimize_scalar(lambda c: parts(c)[3], bounds=(CGRID[0], CGRID[-1]), method="bounded",
                              options={"xatol": 1e-4})
        c = res.x; EH, x, h, L = parts(c)
        eps = 1e-3
        Js = (self.EH(c + eps) + h * TVEC * self.spl(c + eps) - EH - h * x) / eps
        corr = np.sum(w * Js * x) / np.sqrt(np.sum(w * Js * Js) * np.sum(w * x * x))
        fitted = EH + h * x
        ivf = np.array([cg.bs_iv(q, K, T, cl) if q > 0 else np.nan for q, (T, K, cl) in zip(fitted, GRID)])
        at_bound = min(c - CGRID[0], CGRID[-1] - c) < 1e-3
        return c, h, corr, ivf, at_bound


def markets(rng, pool, mgf, h0_true, seed):
    EH = g1.truth_prices(rng, pool, h0_true, mgf)
    zt = pool[rng.integers(0, pool.size, (NTRAIN + 60_000, NMAX))]
    S, H = g1.forward_paths(zt, TRUE, h0_true, 1.0, mgf, keep_h=True)
    cap = capital(S, H, NTRAIN, 1.0)
    out = {}
    for name, h in (("cap", H_TRUE), ("null", 0.0)):
        mkt = EH + h * TVEC * cap
        iv = np.array([cg.bs_iv(q, K, T, cl) for q, (T, K, cl) in zip(mkt, GRID)])
        w = np.array([1 / cg.bs_vega(K, T, s) ** 2 for (T, K, cl), s in zip(GRID, iv)])
        out[name] = (mkt, iv, w)
    with open(f"results_g2_market_seed{seed}.csv", "w", newline="") as f:
        wr = csv.writer(f); wr.writerow(["T", "K", "type", "EH_true", "cap_true", "iv_cap", "iv_null", "signal_volpts"])
        for i, (T, K, cl) in enumerate(GRID):
            wr.writerow([round(T, 4), K, "call" if cl else "put", EH[i], cap[i], out["cap"][1][i], out["null"][1][i],
                         100 * (out["cap"][1][i] - out["null"][1][i])])
    return out


def run_seed(s, pool, mgf, which):
    seed = 41_000 + s
    rng = np.random.default_rng(seed)
    r_long, h0_true = g1.simulate_history(rng, pool, TRUE, NLONG)
    mk = markets(rng, pool, mgf, h0_true, s)
    rows = []

    def record(length, kind, b, setup):
        for name, (mkt, iv, w) in mk.items():
            c, h, corr, ivf, ab = setup.fit(mkt, w)
            rmse = 100 * np.sqrt(np.nanmean((ivf - iv) ** 2))
            rows.append([s, length, name, kind, b, c, h, corr, rmse, int(ab)])
            print(s, length, name, kind, b, round(c, 4), round(h, 4), round(corr, 3), round(rmse, 3), int(ab), flush=True)

    rngd = np.random.default_rng(seed + 500)
    idx = rngd.integers(0, 10**9, (M, NMAX))
    if "oracle" in which:
        st = Setup(pool[idx % pool.size], TRUE, h0_true, mgf)
        record(0, "oracle", -1, st)
    for length in [l for l in (10, 30) if f"y{l}" in which]:
        r = r_long[-NSHORT:] if length == 10 else r_long
        am = arch_model(100 * r, mean="Zero", vol="GARCH", p=1, o=1, q=1, dist="t").fit(disp="off")
        names = ["omega", "alpha[1]", "gamma[1]", "beta[1]"]
        th = am.params[names].values
        cov = am.param_cov.loc[names, names].values
        zres = np.asarray(am.std_resid); zres = zres[np.isfinite(zres)]
        zres = (zres - zres.mean()) / zres.std()
        mgf_e = g1.MGF(zres)
        z = zres[idx % zres.size]
        h0p = am.forecast(horizon=1, reindex=False).variance.values[-1, 0] / 1e4
        record(length, "point", -1, Setup(z, to_p(th), h0p, mgf_e))
        rb = np.random.default_rng(seed + 900 + length)
        b = 0
        while b < B:
            p = to_p(rb.multivariate_normal(th, cov))
            if not stationary(p):
                continue
            record(length, "draw", b, Setup(z, p, filter_h0(r, p), mgf_e))
            b += 1
    return rows


if __name__ == "__main__":
    s = int(sys.argv[1]); which = sys.argv[2]  # e.g. "oracle,y10" or "y30"
    t0 = time.time()
    pool = g1.t_pool(np.random.default_rng(777), 1_000_000, TRUE["nu"])
    mgf = g1.MGF(pool)
    rows = run_seed(s, pool, mgf, which)
    with open(f"results_g2_seed{s}_{which.replace(',', '_')}.csv", "w", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(["seed", "hist_years", "market", "kind", "b", "c_hat", "h_hat", "corr_Jc_Jh", "iv_rmse_volpts", "at_bound"])
        wr.writerows(rows)
    print("done", round(time.time() - t0), "s")
