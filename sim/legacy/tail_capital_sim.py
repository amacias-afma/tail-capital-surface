"""Toy simulation: unhedged residual of a discretely delta-hedged short call,
tail capital by strike, and its translation into implied volatility.

Worlds (all with total annual vol ~20%, martingale under P, r = 0):
  gauss : Gaussian returns (Black-Scholes, discrete hedging only)
  t4    : Student-t(4) daily returns, rescaled to unit variance
  t4j   : Student-t(4) diffusion + compensated downward jumps

Hedge: Black-Scholes delta with sigma = 20%, rebalanced daily (sub-optimal,
so the capital here is an upper bound on Cap*_K).
Price: C(K) = E[H_K] + lam * Cap_K, Cap_K = ES_alpha(L) - E[L],
L = H_K - sum(phi_k dS_k) (residual of the seller).
Exploratory illustration only; not a test of any registered hypothesis.
"""
import json
import numpy as np
from scipy.stats import norm
from scipy.optimize import brentq

S0, T, SIG, NSTEP, NPATH = 100.0, 0.25, 0.20, 63, 200_000
ALPHA, H_RATE = 0.975, 0.12
LAM = H_RATE * T
STRIKES = np.arange(75, 126, 2.5)
dt = T / NSTEP
rng = np.random.default_rng(20261121)


def bs_call(S, K, tau, s):
    tau = np.maximum(tau, 1e-12)
    d1 = (np.log(S / K) + 0.5 * s * s * tau) / (s * np.sqrt(tau))
    return S * norm.cdf(d1) - K * norm.cdf(d1 - s * np.sqrt(tau))


def bs_delta(S, K, tau, s):
    d1 = (np.log(S / K) + 0.5 * s * s * tau) / (s * np.sqrt(tau))
    return norm.cdf(d1)


def bs_vega(K, s=SIG):
    d1 = (np.log(S0 / K) + 0.5 * s * s * T) / (s * np.sqrt(T))
    return S0 * norm.pdf(d1) * np.sqrt(T)


def implied_vol(price, K):
    lo, hi = 1e-4, 3.0
    intrinsic = max(S0 - K, 0.0)
    if price <= intrinsic + 1e-10:
        return np.nan
    return brentq(lambda s: bs_call(S0, K, T, s) - price, lo, hi)


def std_t(df, size):
    x = rng.standard_t(df, size)
    return x / np.sqrt(df / (df - 2))


def paths(world):
    if world == "gauss":
        eps = rng.standard_normal((NPATH, NSTEP))
        ret = SIG * np.sqrt(dt) * eps
    elif world == "t4":
        ret = SIG * np.sqrt(dt) * std_t(4, (NPATH, NSTEP))
    elif world == "t4j":
        lam_j, mu_j, sd_j = 1.5, -0.10, 0.05  # 1.5 jumps/yr, mean -10%
        jump_var = lam_j * (np.exp(2 * mu_j + 2 * sd_j**2) - 2 * np.exp(mu_j + sd_j**2 / 2) + 1)
        sig_d = np.sqrt(max(SIG**2 - jump_var, 1e-6))
        m = np.exp(mu_j + sd_j**2 / 2) - 1
        nj = rng.poisson(lam_j * dt, (NPATH, NSTEP))
        J = np.where(nj > 0, np.exp(rng.normal(mu_j, sd_j, (NPATH, NSTEP))) - 1, 0.0)
        ret = sig_d * np.sqrt(dt) * std_t(4, (NPATH, NSTEP)) + J - lam_j * dt * m
    ret = np.maximum(ret, -0.95)
    S = np.empty((NPATH, NSTEP + 1))
    S[:, 0] = S0
    S[:, 1:] = S0 * np.cumprod(1 + ret, axis=1)
    return S


def es(x, a=ALPHA):
    q = np.quantile(x, a)
    return x[x >= q].mean()


out = {"strikes": STRIKES.tolist(), "lam": LAM, "alpha": ALPHA, "worlds": {}}
tau = T - dt * np.arange(NSTEP)
for world in ["gauss", "t4", "t4j"]:
    S = paths(world)
    dS = np.diff(S, axis=1)
    rows = {"cap": [], "cap_over_vega": [], "iv_dist": [], "iv_total": [], "es_over_sd": []}
    for K in STRIKES:
        phi = bs_delta(S[:, :-1], K, tau[None, :], SIG)
        gain = (phi * dS).sum(axis=1)
        H = np.maximum(S[:, -1] - K, 0.0)
        L = H - gain
        EH = L.mean()  # hedge gain has mean 0 under P: acts as control variate for E[H]
        cap = es(L) - L.mean()
        rows["cap"].append(cap)
        rows["cap_over_vega"].append(cap / bs_vega(K))
        rows["es_over_sd"].append(cap / L.std())
        rows["iv_dist"].append(implied_vol(EH, K))
        rows["iv_total"].append(implied_vol(EH + LAM * cap, K))
    out["worlds"][world] = {k: [round(float(v), 6) for v in vals] for k, vals in rows.items()}
    print(world, "ATM cap", round(rows["cap"][STRIKES.tolist().index(100.0)], 4))

with open("results_tail_capital_sim.json", "w") as f:
    json.dump(out, f, indent=1)
