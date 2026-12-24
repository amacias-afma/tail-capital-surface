"""Locate and remove the -0.08 vol-pt bias of calibrated sigma (case A of calibrate_hmc_grid.py).

Hypothesis (written before running, 2026-12-06): the bias is a basis-projection bias of the HMC
value recursion. Propagating the fitted value V_k = c_k' B(z_k) smooths the payoff kink near
expiry and lowers prices. Under a martingale drift any hedge gives E[H - sum phi dX] = price, so
propagating the realised hedged value V_k = V_{k+1} - phi_k dX_k (phi from the same regression)
should remove the bias.

Part 1 (diagnosis): per-option IV error at sigma_true = 0.20, 10 seeds, configurations:
  base (fitted, deg 4, dt 1/104, M 20k); deg 2, 6, 8; dt 1/52, 1/208; M 80k; realised propagation.
Part 2 (fix check): recalibrate sigma with the realised propagation, 10 seeds.
ACCEPTANCE for the fix: |median(sigma_hat - 0.20)| < 0.02 vol pts.
Exploratory validation; the BS formula only makes quotes and reports IV errors.
"""
import csv
import sys
import numpy as np
from scipy.optimize import brentq
from scipy.stats import norm

S0, R, SIG = 100.0, 0.03, 0.20
MATS = [1 / 12, 0.25, 0.5, 1.0, 2.0]
ZS = [-2, -1.5, -1, -0.5, 0, 0.5, 1, 1.5]


def grid():
    out = []
    for T in MATS:
        F = S0 * np.exp(R * T)
        step = 2.5 if T <= 0.5 else 5.0
        for K in sorted({round(F * np.exp(z * 0.20 * np.sqrt(T)) / step) * step for z in ZS}):
            out.append((T, K, K >= F))
    return out


GRID = grid()


def bs(K, T, s, call):
    d1 = (np.log(S0 / K) + (R + 0.5 * s * s) * T) / (s * np.sqrt(T)); d2 = d1 - s * np.sqrt(T)
    return S0 * norm.cdf(d1) - K * np.exp(-R * T) * norm.cdf(d2) if call else K * np.exp(-R * T) * norm.cdf(-d2) - S0 * norm.cdf(-d1)


def bs_vega(K, T, s):
    d1 = (np.log(S0 / K) + (R + 0.5 * s * s) * T) / (s * np.sqrt(T)); return S0 * norm.pdf(d1) * np.sqrt(T)


def bs_iv(p, K, T, c):
    return brentq(lambda s: bs(K, T, s, c) - p, 1e-4, 3.0)


class Sim:
    def __init__(self, seed, dt, M, deg):
        self.dt, self.deg = dt, deg
        n = int(round(max(MATS) / dt))
        Z = np.random.default_rng(seed).standard_normal((M, n))
        self.W = np.concatenate([np.zeros((M, 1)), np.cumsum(Z, 1) * np.sqrt(dt)], 1)
        self.t = np.arange(n + 1) * dt
        self.B = {}

    def basis(self, k):
        if k not in self.B:
            w = self.W[:, k]; z = (w - w.mean()) / w.std()
            self.B[k] = np.linalg.qr(np.vander(z, self.deg + 1, increasing=True))[0]
        return self.B[k]

    def price(self, sigma, realised):
        S = S0 * np.exp((R - 0.5 * sigma**2) * self.t[None, :] + sigma * self.W)
        X = S * np.exp(-R * self.t)[None, :]
        out = np.empty(len(GRID))
        for T in MATS:
            idx = [i for i, g in enumerate(GRID) if g[0] == T]
            nT = int(round(T / self.dt))
            V = np.column_stack([np.exp(-R * T) * (np.maximum(S[:, nT] - GRID[i][1], 0) if GRID[i][2] else np.maximum(GRID[i][1] - S[:, nT], 0)) for i in idx])
            for k in range(nT - 1, -1, -1):
                dX = (X[:, k + 1] - X[:, k])[:, None]
                if k == 0:
                    A = np.hstack([np.ones_like(dX), dX])
                    out[idx] = np.linalg.lstsq(A, V, rcond=None)[0][0]
                    break
                B = self.basis(k); p = B.shape[1]
                coef = np.linalg.lstsq(np.hstack([B, B * dX]), V, rcond=None)[0]
                if realised:
                    V = V - (B @ coef[p:]) * dX  # realised hedged value, phi from the regression
                else:
                    V = B @ coef[:p]             # fitted value (classical recursion)
        return out


MKT = np.array([bs(K, T, SIG, c) for T, K, c in GRID])
IVM = np.full(len(GRID), SIG)
WGT = np.array([1 / bs_vega(K, T, SIG) ** 2 for T, K, c in GRID])


def part1():
    configs = [("base", 1 / 104, 20_000, 4, False), ("deg2", 1 / 104, 20_000, 2, False), ("deg6", 1 / 104, 20_000, 6, False),
               ("deg8", 1 / 104, 20_000, 8, False), ("dt52", 1 / 52, 20_000, 4, False), ("dt208", 1 / 208, 20_000, 4, False),
               ("M80k", 1 / 104, 80_000, 4, False), ("realised", 1 / 104, 20_000, 4, True)]
    rows = []
    for name, dt, M, deg, real in configs:
        for seed in range(10):
            p = Sim(7000 + seed, dt, M, deg).price(SIG, real)
            for (T, K, c), pp in zip(GRID, p):
                iv = bs_iv(pp, K, T, c) if pp > 0 else np.nan
                rows.append([name, seed, round(T, 4), K, 100 * (iv - SIG)])
        print(name, flush=True)
    with open("results_bias_diag_part1.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["config", "seed", "T", "K", "iv_err_volpts"]); w.writerows(rows)


def calibrate(sim, realised, s0):
    s = s0
    p = sim.price(s, realised)
    for it in range(1, 16):
        J = (sim.price(s + 1e-3, realised) - p) / 1e-3
        step = np.sum(WGT * (p - MKT) * J) / np.sum(WGT * J * J)
        sn = s - step
        pn = sim.price(sn, realised)
        if abs(sn - s) < 1e-6:
            s, p = sn, pn; break
        s, p = sn, pn
    return s, it


def part2():
    rows = []
    for real in [False, True]:
        for seed in range(10):
            sim = Sim(5000 + seed, 1 / 104, 20_000, 4)
            s, it = calibrate(sim, real, 0.17867)
            rows.append(["realised" if real else "fitted", seed, s, 100 * (s - SIG), it])
            print(real, seed, round(s, 6), it, flush=True)
    with open("results_bias_diag_part2.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["propagation", "seed", "sigma_hat", "err_volpts", "iterations"]); w.writerows(rows)


if __name__ == "__main__":
    {"1": part1, "2": part2}[sys.argv[1]]()
