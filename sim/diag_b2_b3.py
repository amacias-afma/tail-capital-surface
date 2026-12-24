"""Diagnostics B2 and B3 (referee triage 2026-12-16; plan approved 16:12). Descriptive, no decision rule.

B2 (R1-M5): error of the cubic spline of Cap*(sigma) used in fit(). V2 Merton world, sigma grid
  s0 * {0.8, 0.9, 1.0, 1.1, 1.2} with s0 = 0.17, exact Cap* at s0 * {0.85, 0.95, 1.05, 1.15} on the same draws.
  Reported as the implied-vol impact of the error in the charge at h = 0.12: 0.12 T dCap / vega.
B3 (R2-F2): sensitivity to the martingale-correction rule. Physical Merton with drift mu_P = 0.08 and jump
  parameters TRUE_B. Rule a (current): shift the diffusion drift only (jump law unchanged).
  Rule b: Esscher transform with theta solving psi(theta+1) - psi(theta) = r: diffusion drift shifted,
  lamJ' = lamJ exp(theta muJ + theta^2 dJ^2 / 2), muJ' = muJ + theta dJ^2, sigma and dJ unchanged.
  Reported: IV of E[H], of the capital charge 0.12 T Cap*, and of their sum under a vs b.
10 seeds (72000+s for B2, 73000+s for B3), M = 20,000, NTRAIN = 8,000.
Usage: python3 diag_b2_b3.py B2|B3"""
import csv
import sys
import numpy as np
from scipy.optimize import brentq
from scipy.interpolate import CubicSpline
import calibrate_hmc_grid as cg
import validate_tail_capital as vt

GRID, R = cg.GRID, cg.R
TB = dict(cg.TRUE_B)
TVEC = np.array([g[0] for g in GRID])
H0 = 0.12


def iv(p):
    return np.array([cg.bs_iv(q, K, T, c) if q > 0 else np.nan for q, (T, K, c) in zip(p, GRID)])


def b2():
    s0 = 0.17
    nodes = s0 * np.array([0.8, 0.9, 1.0, 1.1, 1.2]); mids = s0 * np.array([0.85, 0.95, 1.05, 1.15])
    EH = np.array([cg.merton(K, T, c, TB["sigma"], TB["lam"], TB["mu"], TB["delta"]) for T, K, c in GRID])
    vega = np.array([cg.bs_vega(K, T, v) for (T, K, c), v in zip(GRID, iv(EH))])
    rows = []
    for s in range(10):
        D = cg.Draws(72_000 + s)
        cap = lambda sg: vt.capital(cg.paths(D, "merton", [sg, TB["mu"], TB["delta"]]), D.t, vt.NTRAIN)
        spl = CubicSpline(nodes, np.array([cap(x) for x in nodes]), axis=0)
        for x in mids:
            d = H0 * TVEC * (spl(x) - cap(x)) / vega * 100
            for i, (T, K, c) in enumerate(GRID):
                rows.append([s, round(x / s0, 2), round(T, 4), K, "call" if c else "put", d[i]])
        print("B2", s, flush=True)
    with open("results_diag_b2_spline.csv", "w", newline="") as f:
        wr = csv.writer(f); wr.writerow(["seed", "sigma_factor", "T", "K", "type", "dIV_pts_spline_minus_exact"]); wr.writerows(rows)


def esscher(muP=0.08):
    s, lam, m, d = TB["sigma"], TB["lam"], TB["mu"], TB["delta"]
    b = muP - 0.5 * s * s - lam * (np.exp(m + 0.5 * d * d) - 1)
    psi = lambda u: u * b + 0.5 * s * s * u * u + lam * (np.exp(u * m + 0.5 * u * u * d * d) - 1)
    th = brentq(lambda t: psi(t + 1) - psi(t) - R, -20, 20)
    return th, lam * np.exp(th * m + 0.5 * th * th * d * d), m + th * d * d


def b3():
    th, lamE, muE = esscher()
    print("theta", th, "lam'", lamE, "muJ'", muE, flush=True)
    rules = {"a_drift": (TB["lam"], TB["mu"]), "b_esscher": (lamE, muE)}
    rows = []
    for rule, (lam, mu) in rules.items():
        EH = np.array([cg.merton(K, T, c, TB["sigma"], lam, mu, TB["delta"]) for T, K, c in GRID])
        for s in range(10):
            cg.TRUE_B["lam"] = lam
            D = cg.Draws(73_000 + s)
            cap = vt.capital(cg.paths(D, "merton", [TB["sigma"], mu, TB["delta"]]), D.t, vt.NTRAIN)
            cg.TRUE_B["lam"] = TB["lam"]
            ivEH, ivTot = iv(EH), iv(EH + H0 * TVEC * cap)
            for i, (T, K, c) in enumerate(GRID):
                rows.append([rule, s, round(T, 4), K, "call" if c else "put", EH[i], cap[i], 100 * ivEH[i], 100 * ivTot[i],
                             100 * (ivTot[i] - ivEH[i])])
            print("B3", rule, s, flush=True)
    with open("results_diag_b3_martingale_rule.csv", "w", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(["rule", "seed", "T", "K", "type", "EH", "cap", "iv_EH_pts", "iv_total_pts", "iv_charge_pts"])
        wr.writerows(rows)
    with open("results_diag_b3_esscher_params.csv", "w", newline="") as f:
        wr = csv.writer(f); wr.writerow(["theta", "lamJ_esscher", "muJ_esscher", "muP"]); wr.writerow([th, lamE, muE, 0.08])


if __name__ == "__main__":
    {"B2": b2, "B3": b3}[sys.argv[1]]()
