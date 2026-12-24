"""Can Hedged Monte Carlo replicate Black-Scholes? Known-truth validation.

Method (no Black-Scholes formula inside the pricer):
  Potters-Bouchaud-Sestovic HMC, backward recursion on discounted quantities.
  At each date t_k, on all paths jointly:
     min_{c,b} E[ ( Vhat_{k+1}(X_{k+1}) - sum_a c_a K_a(x_k) - sum_a b_a K_a(x_k) * dX_k )^2 ]
  value basis = hedge basis = orthonormalised polynomials of degree DEG in
  standardised log-price; at t_0 the basis is the constant. Price = Vhat_0.
  Puts priced with the same recursion and the put payoff.

Synthetic market: calls and puts priced with Black-Scholes(SIG_TRUE, R). The BS formula is
used ONLY to create the market quotes and to report errors in volatility points.

Inverse problem: for each strike, sigma_hat(K) solves HMC(sigma; K) = market(K) (Brent),
with common random numbers (same normal shocks for every sigma and strike).
OTM options only: puts for K < F, calls for K >= F.

ACCEPTANCE CRITERIA, written before the first run (2026-12-06):
  Case drift = r: at every OTM strike, median over 10 seeds of |sigma_hat - SIG_TRUE| < 0.10 vol
  points and IQR of (sigma_hat - SIG_TRUE) < 0.10 vol points.
  Cases drift mu != r: negative control, descriptive only (no criterion).
Sensitivity (drift = r, ATM-region strikes): steps n in {25, 50, 100}, degree in {2, 4, 6}.
"""
import csv
import sys
import numpy as np
from scipy.optimize import brentq
from scipy.stats import norm

S0, T, R, SIG_TRUE = 100.0, 0.5, 0.02, 0.20
STRIKES = np.array([80, 85, 90, 95, 100, 105, 110, 115, 120], float)
F = S0 * np.exp(R * T)
NPATH, SEEDS = 20_000, list(range(10))


def bs_price(K, s, call):
    d1 = (np.log(S0 / K) + (R + 0.5 * s * s) * T) / (s * np.sqrt(T))
    d2 = d1 - s * np.sqrt(T)
    if call:
        return S0 * norm.cdf(d1) - K * np.exp(-R * T) * norm.cdf(d2)
    return K * np.exp(-R * T) * norm.cdf(-d2) - S0 * norm.cdf(-d1)


def bs_iv(price, K, call):
    return brentq(lambda s: bs_price(K, s, call) - price, 1e-4, 3.0)


def basis(x, deg):
    z = (x - x.mean()) / (x.std() + 1e-12)
    V = np.vander(z, deg + 1, increasing=True)
    Q, _ = np.linalg.qr(V)
    return Q


def hmc_price(Z, sigma, K, call, drift, nstep, deg):
    dt = T / nstep
    t = np.arange(nstep + 1) * dt
    W = np.concatenate([np.zeros((Z.shape[0], 1)), np.cumsum(Z, axis=1) * np.sqrt(dt)], axis=1)
    S = S0 * np.exp((drift - 0.5 * sigma**2) * t[None, :] + sigma * W)
    X = S * np.exp(-R * t)[None, :]  # discounted underlying
    pay = np.maximum(S[:, -1] - K, 0) if call else np.maximum(K - S[:, -1], 0)
    V = pay * np.exp(-R * T)
    for k in range(nstep - 1, -1, -1):
        dX = X[:, k + 1] - X[:, k]
        if k == 0:
            A = np.column_stack([np.ones_like(dX), dX])
            coef, *_ = np.linalg.lstsq(A, V, rcond=None)
            return coef[0]
        B = basis(np.log(X[:, k]), deg)
        A = np.hstack([B, B * dX[:, None]])
        coef, *_ = np.linalg.lstsq(A, V, rcond=None)
        V = B @ coef[: B.shape[1]]  # fitted value function at t_k


def implied_sigma_hmc(Z, K, call, mkt, drift, nstep, deg):
    f = lambda s: hmc_price(Z, s, K, call, drift, nstep, deg) - mkt
    lo, hi = 0.05, 0.60
    if f(lo) * f(hi) > 0:
        return np.nan
    return brentq(f, lo, hi, xtol=1e-6)


rows = []
cases = [("drift=r", R), ("mu=0.10", 0.10), ("mu=0.25", 0.25)]
for case, drift in cases:
    for seed in SEEDS:
        Z = np.random.default_rng(1000 + seed).standard_normal((NPATH, 50))
        for K in STRIKES:
            call = K >= F
            mkt = bs_price(K, SIG_TRUE, call)
            s_hat = implied_sigma_hmc(Z, K, call, mkt, drift, 50, 4)
            rows.append(["main", case, seed, K, "call" if call else "put", 50, 4, s_hat, 100 * (s_hat - SIG_TRUE)])
        print(case, seed, flush=True)

for nstep in [25, 50, 100]:
    for deg in [2, 4, 6]:
        for seed in SEEDS:
            Z = np.random.default_rng(2000 + seed).standard_normal((NPATH, nstep))
            for K in [90.0, 100.0, 110.0]:
                call = K >= F
                s_hat = implied_sigma_hmc(Z, K, call, bs_price(K, SIG_TRUE, call), R, nstep, deg)
                rows.append(["sens", "drift=r", seed, K, "call" if call else "put", nstep, deg, s_hat, 100 * (s_hat - SIG_TRUE)])
        print("sens", nstep, deg, flush=True)

with open("results_hmc_replicates_bs.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["block", "case", "seed", "K", "type", "nstep", "deg", "sigma_hat", "err_volpts"])
    w.writerows(rows)
