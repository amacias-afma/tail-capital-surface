"""Calibration of a market-like option grid with Hedged Monte Carlo and common random numbers.

Appendix A of the tail-capital theory note. Exploratory validation against a known truth.

Grid: S0 = 100, r = 3%, no dividends. Maturities 1M, 3M, 6M, 1Y, 2Y. Per maturity 8 strikes
K = F * exp(z * 0.20 * sqrt(T)), z in {-2,-1.5,-1,-0.5,0,0.5,1,1.5}, rounded to listing steps
(2.5 for T <= 6M, 5 beyond). OTM only: puts for K < F, calls for K >= F.

Market (truth): case A Black-Scholes sigma = 0.20; case B Merton (sigma 0.15, lambda_J 0.5,
mu_J -0.12, delta_J 0.10) by the Merton series. These formulas are used ONLY to make quotes,
to set weights 1/vega^2 (vega at the market implied vol) and to report errors in vol points.

Pricer: HMC (Potters-Bouchaud), dt = 1/104, orthonormalised polynomial basis of degree 4 in
standardised log-price, martingale drift, M = 20,000 paths. All draws fixed per seed. All
strikes of a maturity solved as one least-squares problem with several right-hand sides.
Calibration: Gauss-Newton with step halving, forward-difference Jacobian on the same draws,
max 15 iterations. Case A fits theta = sigma; case B fits (sigma, mu_J, delta_J), lambda_J fixed.

ACCEPTANCE CRITERIA, written before the first run (2026-12-06), 10 seeds:
  A: median |sigma_hat - 0.20| < 0.10 vol pts; IQR(sigma_hat) < 0.10 vol pts; median iterations <= 6.
  B: median |sigma_hat - 0.15| < 0.5 vol pts; median |mu_hat - mu| < 2 pp; median |delta_hat - delta| < 2 pp;
     median IV RMSE of the fitted grid < 0.20 vol pts. Condition number of J'WJ reported.
"""
import csv
import sys
import numpy as np
from scipy.optimize import brentq
from scipy.stats import norm, poisson
from math import factorial

S0, R = 100.0, 0.03
MATS = [1 / 12, 0.25, 0.5, 1.0, 2.0]
ZS = [-2, -1.5, -1, -0.5, 0, 0.5, 1, 1.5]
DT, M, DEG = 1 / 120, 20_000, 4  # amended 2026-12-06: 1/104 put 1M at 8.67 steps (rounded to 9)
assert all(abs(T / DT - round(T / DT)) < 1e-9 for T in MATS)
TRUE_B = dict(sigma=0.15, lam=0.5, mu=-0.12, delta=0.10)


def grid():
    out = []
    for T in MATS:
        F = S0 * np.exp(R * T)
        step = 2.5 if T <= 0.5 else 5.0
        Ks = sorted({round(F * np.exp(z * 0.20 * np.sqrt(T)) / step) * step for z in ZS})
        for K in Ks:
            out.append((T, K, K >= F))
    return out


GRID = grid()


def bs(K, T, s, call):
    d1 = (np.log(S0 / K) + (R + 0.5 * s * s) * T) / (s * np.sqrt(T))
    d2 = d1 - s * np.sqrt(T)
    if call:
        return S0 * norm.cdf(d1) - K * np.exp(-R * T) * norm.cdf(d2)
    return K * np.exp(-R * T) * norm.cdf(-d2) - S0 * norm.cdf(-d1)


def bs_vega(K, T, s):
    d1 = (np.log(S0 / K) + (R + 0.5 * s * s) * T) / (s * np.sqrt(T))
    return S0 * norm.pdf(d1) * np.sqrt(T)


def bs_iv(p, K, T, call):
    return brentq(lambda s: bs(K, T, s, call) - p, 1e-4, 3.0)


def merton(K, T, call, sigma, lam, mu, delta):
    kappa = np.exp(mu + 0.5 * delta**2) - 1
    lp = lam * (1 + kappa)
    tot = 0.0
    for n in range(60):
        sn = np.sqrt(sigma**2 + n * delta**2 / T)
        rn = R - lam * kappa + n * np.log(1 + kappa) / T
        w = np.exp(-lp * T) * (lp * T) ** n / factorial(n)
        d1 = (np.log(S0 / K) + (rn + 0.5 * sn**2) * T) / (sn * np.sqrt(T))
        d2 = d1 - sn * np.sqrt(T)
        c = S0 * norm.cdf(d1) - K * np.exp(-rn * T) * norm.cdf(d2)
        tot += w * c
    return tot if call else tot - S0 + K * np.exp(-R * T)


def ortho_basis(logx):
    z = (logx - logx.mean()) / (logx.std() + 1e-12)
    Q, _ = np.linalg.qr(np.vander(z, DEG + 1, increasing=True))
    return Q


class Draws:
    def __init__(self, seed):
        rng = np.random.default_rng(seed)
        self.n = int(round(max(MATS) / DT))
        self.Z = rng.standard_normal((M, self.n))
        self.U = rng.random((M, self.n))
        self.Xi = rng.standard_normal((M, self.n))
        self.W = np.concatenate([np.zeros((M, 1)), np.cumsum(self.Z, 1) * np.sqrt(DT)], 1)
        self.t = np.arange(self.n + 1) * DT
        self._gbm_basis = {}
        self.N = poisson.ppf(self.U, TRUE_B["lam"] * DT)  # lambda_J fixed: counts drawn once
        self.sqrtN = np.sqrt(self.N)


def paths(D, model, th):
    t = D.t
    if model == "gbm":
        s = th[0]
        return S0 * np.exp((R - 0.5 * s * s) * t[None, :] + s * D.W)
    s, mu, de = th
    lam = TRUE_B["lam"]
    kappa = np.exp(mu + 0.5 * de**2) - 1
    J = mu * D.N + de * D.sqrtN * D.Xi
    lnS = np.log(S0) + (R - lam * kappa - 0.5 * s * s) * t[None, :] + s * D.W
    lnS[:, 1:] += np.cumsum(J, 1)
    return np.exp(lnS)


def hmc_grid(D, model, th):
    S = paths(D, model, th)
    X = S * np.exp(-R * D.t)[None, :]
    prices = np.empty(len(GRID))
    for T in MATS:
        idx = [i for i, g in enumerate(GRID) if g[0] == T]
        nT = int(round(T / DT))
        V = np.column_stack([
            np.exp(-R * T) * (np.maximum(S[:, nT] - GRID[i][1], 0) if GRID[i][2] else np.maximum(GRID[i][1] - S[:, nT], 0))
            for i in idx])
        for k in range(nT - 1, -1, -1):
            dX = (X[:, k + 1] - X[:, k])[:, None]
            if k == 0:
                A = np.hstack([np.ones_like(dX), dX])
                coef, *_ = np.linalg.lstsq(A, V, rcond=None)
                prices[idx] = coef[0]
                break
            if model == "gbm":
                key = k
                if key not in D._gbm_basis:
                    D._gbm_basis[key] = ortho_basis(D.W[:, k])  # sigma-free for GBM
                B = D._gbm_basis[key]
            else:
                B = ortho_basis(np.log(X[:, k]))
            A = np.hstack([B, B * dX])
            coef, *_ = np.linalg.lstsq(A, V, rcond=None)
            V = B @ coef[: B.shape[1]]
    return prices


def calibrate(D, model, mkt, w, th0, hs, lo, hi):
    th = np.array(th0, float)
    p = hmc_grid(D, model, th)
    L = np.sum(w * (p - mkt) ** 2)
    it = 0
    for it in range(1, 16):
        r = p - mkt
        J = np.empty((len(mkt), len(th)))
        for a in range(len(th)):
            tp = th.copy(); tp[a] += hs[a]
            J[:, a] = (hmc_grid(D, model, tp) - p) / hs[a]
        H = J.T @ (w[:, None] * J)
        step = np.linalg.solve(H, J.T @ (w * r))
        cond = np.linalg.cond(H)
        accepted = False
        for _ in range(8):
            tn = np.clip(th - step, lo, hi)
            pn = hmc_grid(D, model, tn)
            Ln = np.sum(w * (pn - mkt) ** 2)
            if Ln <= L:
                accepted = True
                break
            step /= 2
        conv = np.max(np.abs(tn - th)) < 1e-5
        th, p, L = tn, pn, Ln
        if conv or not accepted:
            break
    return th, p, it, cond


def run(case):
    if case == "A":
        mkt = np.array([bs(K, T, 0.20, c) for T, K, c in GRID])
        model, th0, hs = "gbm", None, [1e-3]
        lo, hi = [0.01], [1.0]
    else:
        b = TRUE_B
        mkt = np.array([merton(K, T, c, b["sigma"], b["lam"], b["mu"], b["delta"]) for T, K, c in GRID])
        model, hs = "merton", [1e-3, 1e-3, 1e-3]
        lo, hi = [0.01, -0.5, 0.005], [1.0, 0.3, 0.5]
    iv_mkt = np.array([bs_iv(p, K, T, c) for p, (T, K, c) in zip(mkt, GRID)])
    w = np.array([1 / bs_vega(K, T, s) ** 2 for (T, K, c), s in zip(GRID, iv_mkt)])
    i1y = [i for i, g in enumerate(GRID) if g[0] == 1.0]
    atm = min(i1y, key=lambda i: abs(GRID[i][1] - S0 * np.exp(R)))
    s0 = np.sqrt(2 * np.pi / 1.0) * mkt[atm] / S0  # Brenner-Subrahmanyam, no BS formula
    th0 = [s0] if case == "A" else [s0, -0.05, 0.05]
    rows = []
    for seed in range(10):
        D = Draws(5000 + seed)
        th, p, it, cond = calibrate(D, model, mkt, w, th0, hs, lo, hi)
        iv_fit = np.array([bs_iv(pp, K, T, c) if pp > 0 else np.nan for pp, (T, K, c) in zip(p, GRID)])
        rmse = 100 * np.sqrt(np.nanmean((iv_fit - iv_mkt) ** 2))
        rows.append([case, seed, *np.round(th, 6), it, cond, rmse, round(100 * th0[0], 3)])
        print(case, seed, np.round(th, 5), it, round(rmse, 4), f"{cond:.2e}", flush=True)
    hdr = ["case", "seed", "sigma"] + (["mu_J", "delta_J"] if case == "B" else []) + ["iterations", "cond_JWJ", "iv_rmse_volpts", "sigma0_volpts"]
    with open(f"results_calibrate_hmc_grid_{case}.csv", "w", newline="") as f:
        wr = csv.writer(f); wr.writerow(hdr); wr.writerows(rows)
    with open("results_calibrate_hmc_grid_grid.csv", "w", newline="") as f:
        wr = csv.writer(f); wr.writerow(["T", "K", "type", "mkt_price_" + case, "mkt_iv_" + case])
        for (T, K, c), pm, iv in zip(GRID, mkt, iv_mkt):
            wr.writerow([round(T, 4), K, "call" if c else "put", pm, iv])


if __name__ == "__main__":
    run(sys.argv[1])
