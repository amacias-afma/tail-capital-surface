"""G1 diagnostic (POST-HOC, written after seeing G1 fail its criterion; not an acceptance test).

Purpose: locate the source of the G1 surface error by replacing estimated pieces with true ones.
  O2: true GJR parameters, true h0, innovations from the true pool  -> isolates HMC + calibration
  O1: true GJR parameters, true h0, innovations from the FHS residual pool of the history
       -> isolates the effect of the innovation pool
  EST: estimated parameters and h0, FHS pool (= G1, recomputed with the 2-D basis only)
Same seeds, history, truth and calibration as g1_gjr_fhs.py; 2-D basis only.
"""
import csv
import sys
import numpy as np
from scipy.optimize import minimize_scalar
from arch import arch_model
import calibrate_hmc_grid as cg
import g1_gjr_fhs as g


def calib(zf, p, h0, mgf, mkt, w, ivm):
    cache = {}

    def loss(c):
        if c not in cache:
            S, H = g.forward_paths(zf, p, h0, c, mgf, keep_h=True)
            pr = g.hmc_prices(S, H, True)
            cache[c] = (pr, np.sum(w * (pr - mkt) ** 2))
        return cache[c][1]

    opt = minimize_scalar(loss, bounds=(0.6, 1.6), method="bounded", options={"xatol": 1e-4})
    pr = cache[opt.x][0]
    ivf = np.array([cg.bs_iv(pp, K, T, c) if pp > 0 else np.nan for pp, (T, K, c) in zip(pr, g.GRID)])
    return opt.x, 100 * np.sqrt(np.nanmean((ivf - ivm) ** 2))


def run_seed(seed, pool, mgf):
    rng = np.random.default_rng(31_000 + seed)  # identical stream to g1_gjr_fhs.run_seed
    r_hist, h0_true = g.simulate_history(rng, pool, g.TRUE, g.NHIST)
    am = arch_model(100 * r_hist, mean="Zero", vol="GARCH", p=1, o=1, q=1, dist="t").fit(disp="off")
    pr = am.params
    est = dict(omega=pr["omega"] / 1e4, alpha=pr["alpha[1]"], gamma=pr["gamma[1]"], beta=pr["beta[1]"])
    h0_est = am.forecast(horizon=1, reindex=False).variance.values[-1, 0] / 1e4
    zres = np.asarray(am.std_resid); zres = zres[np.isfinite(zres)]; zres = (zres - zres.mean()) / zres.std()
    mkt = g.truth_prices(rng, pool, h0_true, mgf)
    ivm = np.array([cg.bs_iv(p, K, T, c) for p, (T, K, c) in zip(mkt, g.GRID)])
    w = np.array([1 / cg.bs_vega(K, T, s) ** 2 for (T, K, c), s in zip(g.GRID, ivm)])
    n = int(round(max(g.MATS) / g.DT))
    idx = rng.integers(0, 10**9, (g.M, n))
    z_true = pool[idx % pool.size]
    z_fhs = zres[idx % zres.size]
    mgf_fhs = g.MGF(zres)
    out = [seed]
    for name, zf, p, h0, m in [("O2", z_true, g.TRUE, h0_true, mgf), ("O1", z_fhs, g.TRUE, h0_true, mgf_fhs),
                               ("EST", z_fhs, est, h0_est, mgf_fhs)]:
        c, rmse = calib(zf, p, h0, m, mkt, w, ivm)
        out += [c, rmse]
        print(seed, name, round(c, 4), round(rmse, 3), flush=True)
    return out


if __name__ == "__main__":
    seeds = [int(s) for s in sys.argv[1].split(",")]
    pool = g.t_pool(np.random.default_rng(777), 1_000_000, g.TRUE["nu"])
    mgf = g.MGF(pool)
    rows = [run_seed(s, pool, mgf) for s in seeds]
    with open(f"results_g1_oracle_{sys.argv[2]}.csv", "w", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(["seed", "c_O2", "rmse_O2", "c_O1", "rmse_O1", "c_EST", "rmse_EST"])
        wr.writerows(rows)
