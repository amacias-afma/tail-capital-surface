"""V3c: mixed market, jump risk premium AND capital charge.

Market: Merton price under the moderate-premium Q of V3b (lamJ 0.75, muJ -0.14, dJ 0.11; sigma 0.15)
plus h_true * T * Cap*_true with h_true = 0.12, where Cap*_true is the capital under P computed in the
V2 high-precision run (results_validate_capital_market_V2.csv, column cap_true; same grid).
Method: as in V3 (true P shape, sigma and h fitted, interval [0.5, 1.2] x sigma0, at_bound flag).

QUESTIONS AND RULES, written before the first run (2026-12-13), 10 seeds:
  Q1 (descriptive): median bias of h_hat relative to 0.12.
  Q2 additivity: "additive confounding" if |median h_hat - (0.12 + median h_hat of V3b)| < 0.02,
     with median h_hat of V3b read from results_v3_V3b.csv.
  Q3 flagging: the gates flag the market as not pure capital if band violation or IV RMSE > 0.25
     vol pts holds in at least 8 of 10 seeds (h plausibility is not used as a flag; see V3).
Exploratory validation on synthetic markets.
"""
import csv
import numpy as np
import pandas as pd
import calibrate_hmc_grid as cg
import validate_tail_capital as vt
from v3_premium_vs_capital import band_check, QS, P

GRID, R, S0 = cg.GRID, cg.R, cg.S0
H_TRUE = 0.12


def main():
    q = QS["V3b"]
    capm = pd.read_csv("results_validate_capital_market_V2.csv")
    assert len(capm) == len(GRID)
    for (T, K, c), (_, row) in zip(GRID, capm.iterrows()):
        assert abs(row["T"] - round(T, 4)) < 1e-9 and abs(row["K"] - K) < 1e-9
    cap_true = capm["cap_true"].to_numpy()
    Tvec = np.array([g[0] for g in GRID])
    eq = np.array([cg.merton(K, T, c, P["sigma"], q["lam"], q["mu"], q["delta"]) for T, K, c in GRID])
    mkt = eq + H_TRUE * Tvec * cap_true
    ivm = np.array([cg.bs_iv(p, K, T, c) for p, (T, K, c) in zip(mkt, GRID)])
    w = np.array([1 / cg.bs_vega(K, T, s) ** 2 for (T, K, c), s in zip(GRID, ivm)])
    i1y = [i for i, g in enumerate(GRID) if g[0] == 1.0]
    atm = min(i1y, key=lambda i: abs(GRID[i][1] - S0 * np.exp(R)))
    s0 = np.sqrt(2 * np.pi) * mkt[atm] / S0
    rows = []
    for seed in range(10):
        D = cg.Draws(9000 + seed)
        s, h, corr, info, ivf, _ = vt.fit(D, "merton", mkt, w, Tvec, s0, factors=[0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2])
        atb = vt.fit.at_bound
        rmse = 100 * np.sqrt(np.nanmean((ivf - ivm) ** 2))
        viol, whi, wlo = band_check(s, h, q)
        flag = viol or rmse > 0.25
        rows.append(["V3c", seed, s, h, rmse, corr, info, int(viol), whi, wlo, int(flag), int(atb)])
        print("V3c", seed, round(s, 5), round(h, 4), round(rmse, 3), viol, round(whi, 3), flag, "at_bound" if atb else "", flush=True)
    with open("results_v3c_mixed.csv", "w", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(["case", "seed", "sigma_hat", "h_hat", "iv_rmse_volpts", "corr_Jsigma_Jh", "info_h",
                     "band_violated", "max_ratio_over_upper", "min_ratio_over_lower", "flagged", "sigma_at_bound"])
        wr.writerows(rows)


if __name__ == "__main__":
    main()
