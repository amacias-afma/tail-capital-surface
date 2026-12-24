"""Diagnostic B1 (referee R2-F8): in-sample bias of the variance HMC fair value.
Plan approved 2026-12-16 16:12 (projects/tail-capital-referee-triage-2026-12-16.md). Descriptive diagnostic,
no decision rule; it decides whether the remediation re-run needs cross-fitting.
Compares, at the TRUE parameters, against the exact price:
  insample : cg.hmc_grid (coefficients fit and price read on the same M paths) -- current estimator
  crossfit : 2-fold; hedge coefficients fit on one half, pathwise hedged payoff H - sum phi_k dX_k averaged
             on the other half, folds swapped and averaged (unbiased under martingale scenarios)
  plain    : plain MC mean of H (unbiased, noisy)
Worlds: V1 (GBM sigma 0.20, BS truth) and V2 (Merton TRUE_B, Merton formula truth). M = 20,000, 10 seeds 70000+s.
Output: results_diag_b1_hmc.csv (per seed and option: errors in price and IV points)."""
import csv
import numpy as np
import calibrate_hmc_grid as cg

GRID, MATS, R, DT = cg.GRID, cg.MATS, cg.R, cg.DT


def raw_basis_fit(x, deg=cg.DEG):
    m, s = x.mean(), x.std() + 1e-12
    V = np.vander((x - m) / s, deg + 1, increasing=True)
    Q, Rm = np.linalg.qr(V)
    return Q, (m, s, Rm)


def raw_basis_eval(x, prm, deg=cg.DEG):
    m, s, Rm = prm
    return np.vander((x - m) / s, deg + 1, increasing=True) @ np.linalg.inv(Rm)


def crossfit(S, t):
    X = S * np.exp(-R * t)[None, :]
    n = S.shape[0]; half = n // 2
    folds = [(np.arange(half), np.arange(half, n)), (np.arange(half, n), np.arange(half))]
    out = np.zeros(len(GRID))
    for fit_idx, ev_idx in folds:
        for T in MATS:
            idx = [i for i, g in enumerate(GRID) if g[0] == T]
            nT = int(round(T / DT))
            pay = lambda rows: np.column_stack([np.exp(-R * T) * (np.maximum(S[rows, nT] - GRID[i][1], 0) if GRID[i][2]
                                                else np.maximum(GRID[i][1] - S[rows, nT], 0)) for i in idx])
            V = pay(fit_idx)
            gains = np.zeros((len(ev_idx), len(idx)))
            for k in range(nT - 1, -1, -1):
                dXf = (X[fit_idx, k + 1] - X[fit_idx, k])[:, None]
                dXe = (X[ev_idx, k + 1] - X[ev_idx, k])[:, None]
                if k == 0:
                    A = np.hstack([np.ones_like(dXf), dXf])
                    coef = np.linalg.lstsq(A, V, rcond=None)[0]
                    gains += dXe * coef[1][None, :]
                    break
                Bf, prm = raw_basis_fit(np.log(X[fit_idx, k]))
                A = np.hstack([Bf, Bf * dXf])
                coef = np.linalg.lstsq(A, V, rcond=None)[0]
                p = Bf.shape[1]
                Be = raw_basis_eval(np.log(X[ev_idx, k]), prm)
                gains += (Be @ coef[p:]) * dXe
                V = Bf @ coef[:p]
            out[idx] += (pay(ev_idx) - gains).mean(0) / 2
    return out


def iv(p):
    return np.array([cg.bs_iv(q, K, T, c) if q > 0 else np.nan for q, (T, K, c) in zip(p, GRID)])


if __name__ == "__main__":
    TB = cg.TRUE_B
    worlds = {
        "V1": ("gbm", [0.20], np.array([cg.bs(K, T, 0.20, c) for T, K, c in GRID])),
        "V2": ("merton", [TB["sigma"], TB["mu"], TB["delta"]],
               np.array([cg.merton(K, T, c, TB["sigma"], TB["lam"], TB["mu"], TB["delta"]) for T, K, c in GRID])),
    }
    rows = []
    for w, (model, th, truth) in worlds.items():
        ivt = iv(truth)
        for s in range(10):
            D = cg.Draws(70_000 + s)
            S = cg.paths(D, model, th)
            ins = cg.hmc_grid(D, model, th)
            cf = crossfit(S, D.t)
            plain = np.array([np.exp(-R * T) * (np.maximum(S[:, int(round(T / DT))] - K, 0) if c
                              else np.maximum(K - S[:, int(round(T / DT))], 0)).mean() for T, K, c in GRID])
            for name, p in (("insample", ins), ("crossfit", cf), ("plain", plain)):
                e_iv = 100 * (iv(p) - ivt)
                for i, (T, K, c) in enumerate(GRID):
                    rows.append([w, s, name, round(T, 4), K, "call" if c else "put", p[i] - truth[i], e_iv[i]])
            print(w, s, flush=True)
    with open("results_diag_b1_hmc.csv", "w", newline="") as f:
        wr = csv.writer(f); wr.writerow(["world", "seed", "estimator", "T", "K", "type", "err_price", "err_iv_pts"])
        wr.writerows(rows)
