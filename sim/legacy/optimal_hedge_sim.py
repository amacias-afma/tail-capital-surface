"""Tail capital by strike under four hedges, measured out of sample.

Hedge family (linear span, convex, contains 0):
  phi_k = a_0 + sum_j a_j * Delta_BS(S_k, tau_k; K, sigma_j)
so the hedge gain G(a) = sum_j a_j G_j is linear in a.

Hedges compared (fit on TRAIN paths, evaluated on TEST paths):
  bs      : a = Delta_BS at sigma = 20% (baseline of tail_capital_sim.py)
  var     : variance-optimal, OLS of H on G_j with intercept
  es      : ES_alpha-optimal, Rockafellar-Uryasev LP, no anchor (kappa = 0)
  anchor  : ES_alpha + kappa * ||a - a_var||_1  (L1 anchor to the variance solution)

Price under each hedge: C = E[L] + lam * (ES_alpha(L) - E[L]), L = H - G(a), test sample.
Exploratory illustration on toy worlds; kappa is an illustrative choice, not tuned.
"""
import csv
import json
import numpy as np
from scipy.optimize import linprog, brentq
from scipy.stats import norm

S0, T, SIG, NSTEP = 100.0, 0.25, 0.20, 63
NTRAIN, NTEST = 20_000, 80_000
ALPHA, LAM, KAPPA = 0.975, 0.12 * 0.25, 0.05
STRIKES = np.arange(75, 126, 5.0)
SIGMAS = [0.12, 0.16, 0.20, 0.25, 0.32, 0.40]
dt = T / NSTEP
tau = T - dt * np.arange(NSTEP)
rng = np.random.default_rng(20261121)


def bs_call(S, K, t, s):
    d1 = (np.log(S / K) + 0.5 * s * s * t) / (s * np.sqrt(t))
    return S * norm.cdf(d1) - K * norm.cdf(d1 - s * np.sqrt(t))


def bs_delta(S, K, t, s):
    return norm.cdf((np.log(S / K) + 0.5 * s * s * t) / (s * np.sqrt(t)))


def implied_vol(price, K):
    if price <= max(S0 - K, 0.0) + 1e-10:
        return float("nan")
    return brentq(lambda s: bs_call(S0, K, T, s) - price, 1e-4, 3.0)


def std_t(df, size):
    return rng.standard_t(df, size) / np.sqrt(df / (df - 2))


def paths(world, n):
    if world == "gauss":
        ret = SIG * np.sqrt(dt) * rng.standard_normal((n, NSTEP))
    elif world == "t4":
        ret = SIG * np.sqrt(dt) * std_t(4, (n, NSTEP))
    else:
        lj, mj, sj = 1.5, -0.10, 0.05
        jv = lj * (np.exp(2 * mj + 2 * sj**2) - 2 * np.exp(mj + sj**2 / 2) + 1)
        sd = np.sqrt(SIG**2 - jv)
        m = np.exp(mj + sj**2 / 2) - 1
        nj = rng.poisson(lj * dt, (n, NSTEP))
        J = np.where(nj > 0, np.exp(rng.normal(mj, sj, (n, NSTEP))) - 1, 0.0)
        ret = sd * np.sqrt(dt) * std_t(4, (n, NSTEP)) + J - lj * dt * m
    ret = np.maximum(ret, -0.95)
    S = np.empty((n, NSTEP + 1))
    S[:, 0] = S0
    S[:, 1:] = S0 * np.cumprod(1 + ret, axis=1)
    return S


def es(x):
    q = np.quantile(x, ALPHA)
    return x[x >= q].mean()


def basis_gains(S, K):
    dS = np.diff(S, axis=1)
    cols = [dS.sum(axis=1)]  # a_0: constant holding
    for s in SIGMAS:
        cols.append((bs_delta(S[:, :-1], K, tau[None, :], s) * dS).sum(axis=1))
    return np.column_stack(cols)


def fit_var(G, H):
    X = np.column_stack([np.ones(len(H)), G])
    coef, *_ = np.linalg.lstsq(X, H, rcond=None)
    return coef[1:]


def fit_es(G, H, anchor=None, kappa=0.0):
    """min_a  t + 1/((1-a)n) sum u_i + kappa*||a-anchor||_1
       s.t.   u_i >= H_i - G_i a - t,  u_i >= 0.
    Variables: a (p, free), t (free), u (n, >=0), w (p, >=0, |a-anchor| <= w)."""
    n, p = G.shape
    use_w = anchor is not None and kappa > 0
    nw = p if use_w else 0
    nv = p + 1 + n + nw
    c = np.zeros(nv)
    c[p] = 1.0
    c[p + 1:p + 1 + n] = 1.0 / ((1 - ALPHA) * n)
    if use_w:
        c[p + 1 + n:] = kappa
    from scipy.sparse import hstack, eye, csr_matrix, vstack
    # -G a - t - u <= -H
    A1 = hstack([csr_matrix(-G), csr_matrix(-np.ones((n, 1))), -eye(n), csr_matrix((n, nw))])
    b1 = -H
    blocks, rhs = [A1], [b1]
    if use_w:
        Ia = eye(p)
        z = csr_matrix((p, 1 + n))
        blocks.append(hstack([Ia, z, -eye(p)]))
        rhs.append(anchor)
        blocks.append(hstack([-Ia, z, -eye(p)]))
        rhs.append(-anchor)
    A = vstack(blocks).tocsr()
    b = np.concatenate(rhs)
    bounds = [(None, None)] * (p + 1) + [(0, None)] * (n + nw)
    res = linprog(c, A_ub=A, b_ub=b, bounds=bounds, method="highs")
    assert res.status == 0, res.message
    return res.x[:p]


rows = []
summary = {"strikes": STRIKES.tolist(), "worlds": {}}
for world in ["gauss", "t4", "t4j"]:
    S = paths(world, NTRAIN + NTEST)
    Str, Ste = S[:NTRAIN], S[NTRAIN:]
    summary["worlds"][world] = {h: {"cap": [], "iv": [], "sd": []} for h in ["bs", "var", "es", "anchor"]}
    for K in STRIKES:
        Gtr, Gte = basis_gains(Str, K), basis_gains(Ste, K)
        Htr, Hte = np.maximum(Str[:, -1] - K, 0), np.maximum(Ste[:, -1] - K, 0)
        a_bs = np.zeros(1 + len(SIGMAS))
        a_bs[1 + SIGMAS.index(0.20)] = 1.0
        a_var = fit_var(Gtr, Htr)
        a_es = fit_es(Gtr, Htr)
        a_anc = fit_es(Gtr, Htr, anchor=a_var, kappa=KAPPA)
        for name, a in [("bs", a_bs), ("var", a_var), ("es", a_es), ("anchor", a_anc)]:
            L = Hte - Gte @ a
            # E[H] estimated with the BS-delta hedge as control variate (hedge gain mean 0 under P)
            cap = es(L) - L.mean()
            price = (Hte - Gte @ a_bs).mean() + LAM * cap
            iv = implied_vol(price, K)
            summary["worlds"][world][name]["cap"].append(round(float(cap), 4))
            summary["worlds"][world][name]["iv"].append(round(100 * iv, 3))
            summary["worlds"][world][name]["sd"].append(round(float(L.std()), 4))
            rows.append([world, K, name, cap, L.std(), iv])
        print(world, K, {n: summary["worlds"][world][n]["cap"][-1] for n in ["bs", "var", "es", "anchor"]}, flush=True)
    # distribution-only implied vol (lambda = 0)
    summary["worlds"][world]["iv_dist"] = []
    for K in STRIKES:
        G = basis_gains(Ste, K)
        a_bs = np.zeros(1 + len(SIGMAS)); a_bs[1 + SIGMAS.index(0.20)] = 1.0
        summary["worlds"][world]["iv_dist"].append(round(100 * implied_vol((np.maximum(Ste[:, -1] - K, 0) - G @ a_bs).mean(), K), 3))

with open("results_optimal_hedge_sim.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["world", "K", "hedge", "cap_test", "sd_test", "iv_total"])
    w.writerows(rows)
with open("results_optimal_hedge_sim.json", "w") as f:
    json.dump(summary, f)
