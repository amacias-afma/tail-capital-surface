"""V3: can the method tell a jump risk premium from a capital charge?

Market: Merton prices under a pricing measure Q that differs from P by a classical jump risk
premium, with NO capital charge. Diffusion volatility is the same under P and Q.
  P (history, used by the method): sigma 0.15, lamJ 0.50, muJ -0.12, dJ 0.10 (calibrate_hmc_grid.TRUE_B)
  V3  (strong premium):   Q: lamJ 1.00, muJ -0.18, dJ 0.12
  V3b (moderate premium): Q: lamJ 0.75, muJ -0.14, dJ 0.11
The method is run exactly as in validate_tail_capital.py with dynamics Merton and jump shape fixed
at P; sigma and h are fitted (h >= 0, lambda_T = h T).

DECISION RULE, written before the first run (2026-12-12). The method DISTINGUISHES premium from
capital in a seed if at least one of these holds:
  (a) band violation: for some maturity T and some s with P-density of S_T above 1e-4 times its
      maximum, q(s)/p(s) > 1 - lam + lam/(1-alpha) or q(s)/p(s) < 1 - lam, with lam = h_hat * T,
      q the Q-density of S_T and p the P-density at the fitted sigma (both Merton mixtures, drift r);
  (b) h_hat outside [0.05, 0.25];
  (c) IV RMSE of the fit > 0.25 vol points.
Verdict for a case: "distinguished" if at least 8 of the seeds satisfy (a), (b) or (c);
"not distinguished" if at most 2 do; otherwise "inconclusive". A "not distinguished" verdict
is a publishable negative: the capital reading would be confounded with jump risk premia.
Seeds: V3 10, V3b 5. Exploratory validation on synthetic markets.
"""
import csv
import sys
import numpy as np
from math import factorial
from scipy.stats import norm
import calibrate_hmc_grid as cg
import validate_tail_capital as vt

ALPHA = 0.975
P = cg.TRUE_B
QS = {"V3": dict(lam=1.00, mu=-0.18, delta=0.12), "V3b": dict(lam=0.75, mu=-0.14, delta=0.11)}
GRID, R, S0 = cg.GRID, cg.R, cg.S0


def merton_density(s, T, sigma, lam, mu, delta):
    kappa = np.exp(mu + 0.5 * delta**2) - 1
    x = np.log(s / S0)
    out = np.zeros_like(s)
    for n in range(40):
        m = (R - lam * kappa - 0.5 * sigma**2) * T + n * mu
        v = sigma**2 * T + n * delta**2
        w = np.exp(-lam * T) * (lam * T) ** n / factorial(n)
        out += w * norm.pdf(x, m, np.sqrt(v)) / s
    return out


def band_check(sig_hat, h_hat, q):
    worst_hi, worst_lo, viol = 0.0, np.inf, False
    for T in cg.MATS:
        s = np.linspace(5, 400, 20_000)
        p = merton_density(s, T, sig_hat, P["lam"], P["mu"], P["delta"])
        qq = merton_density(s, T, P["sigma"], q["lam"], q["mu"], q["delta"])
        m = p > 1e-4 * p.max()
        ratio = qq[m] / p[m]
        lam = h_hat * T
        hi, lo = 1 - lam + lam / (1 - ALPHA), 1 - lam
        worst_hi, worst_lo = max(worst_hi, ratio.max() / hi), min(worst_lo, ratio.min() / lo if lo > 0 else np.inf)
        viol |= bool(ratio.max() > hi or ratio.min() < lo)
    return viol, worst_hi, worst_lo


def run(case):
    q = QS[case]
    mkt = np.array([cg.merton(K, T, c, P["sigma"], q["lam"], q["mu"], q["delta"]) for T, K, c in GRID])
    Tvec = np.array([g[0] for g in GRID])
    ivm = np.array([cg.bs_iv(p, K, T, c) for p, (T, K, c) in zip(mkt, GRID)])
    w = np.array([1 / cg.bs_vega(K, T, s) ** 2 for (T, K, c), s in zip(GRID, ivm)])
    i1y = [i for i, g in enumerate(GRID) if g[0] == 1.0]
    atm = min(i1y, key=lambda i: abs(GRID[i][1] - S0 * np.exp(R)))
    s0 = np.sqrt(2 * np.pi) * mkt[atm] / S0
    rows = []
    for seed in range(10 if case == "V3" else 5):
        D = cg.Draws(9000 + seed)
        s, h, corr, info, ivf, _ = vt.fit(D, "merton", mkt, w, Tvec, s0)
        rmse = 100 * np.sqrt(np.nanmean((ivf - ivm) ** 2))
        viol, whi, wlo = band_check(s, h, q)
        dist = viol or not (0.05 <= h <= 0.25) or rmse > 0.25
        rows.append([case, seed, s, h, rmse, corr, info, int(viol), whi, wlo, int(dist)])
        print(case, seed, round(s, 5), round(h, 4), round(rmse, 3), viol, round(whi, 3), round(wlo, 3), dist, flush=True)
    with open(f"results_v3_{case}.csv", "w", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(["case", "seed", "sigma_hat", "h_hat", "iv_rmse_volpts", "corr_Jsigma_Jh", "info_h",
                     "band_violated", "max_ratio_over_upper", "min_ratio_over_lower", "distinguished"])
        wr.writerows(rows)
    with open(f"results_v3_{case}_market.csv", "w", newline="") as f:
        wr = csv.writer(f); wr.writerow(["T", "K", "type", "mkt", "mkt_iv"])
        for (T, K, c), pm, iv in zip(GRID, mkt, ivm):
            wr.writerow([round(T, 4), K, "call" if c else "put", pm, iv])


if __name__ == "__main__":
    run(sys.argv[1])
