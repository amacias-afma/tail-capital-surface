"""G1: P infrastructure with GJR-GARCH + filtered historical simulation, validated against known truth.

True P (daily, S&P-like): GJR-GARCH(1,1), omega 2e-6, alpha 0.02, gamma 0.15, beta 0.88
(persistence alpha + gamma/2 + beta = 0.975), innovations: a fixed pool of 1,000,000 standardised
Student-t(7) draws (the "true" innovation law; finite pool so that the exponential moment exists).
Each seed: simulate 2,520 days of history, estimate GJR-GARCH with Student-t by maximum likelihood (arch),
take the standardised residuals as the FHS pool and the one-step-ahead variance as h0.

Forward paths (both truth and method), log returns with exact conditional martingale compensation:
  x_k = c * sqrt(h_k) * z_k - log m(c * sqrt(h_k)) + r dt,  m(s) = E_pool[exp(s z)]
  h_{k+1} = omega + (alpha + gamma 1{z_k < 0}) h_k z_k^2 + beta h_k
so E[S_{k+1}/S_k | F_k] = exp(r dt) exactly under the pool law. c is the free scale (c = 1: estimated model).
Truth: plain Monte Carlo with the TRUE parameters and true pool, 400,000 paths, from the TRUE h0 of the
history (no capital charge). Grid as calibrate_hmc_grid.GRID; dt = 1/252 (all maturities whole days).

Method: FHS paths (20,000) from the estimated model; fair values by variance HMC with a two-dimensional
basis (tensor polynomials of degree 3 in standardised log X and log h); c calibrated by bounded Brent on
the vega-weighted squared price error, h_cap fixed at 0 (pricing infrastructure only).
Also reported: the same with a one-dimensional basis (log X only), which should also be unbiased under
the martingale (E[H] does not depend on the hedge) but noisier.

ACCEPTANCE CRITERIA, written before the first run (2026-12-13), 10 seeds:
  median IV RMSE of the calibrated surface against truth < 0.15 vol pts; median c_hat in [0.9, 1.1].
Descriptive: parameter recovery from the 10-year history; 1-D vs 2-D basis RMSE.
"""
import csv
import sys
import numpy as np
from scipy.optimize import minimize_scalar
from arch import arch_model
import calibrate_hmc_grid as cg

R, S0 = cg.R, cg.S0
DT = 1 / 252
MATS = cg.MATS
GRID = cg.GRID
assert all(abs(T / DT - round(T / DT)) < 1e-9 for T in MATS)
TRUE = dict(omega=2e-6, alpha=0.02, gamma=0.15, beta=0.88, nu=7.0)
NHIST, M, MTRUTH = 2520, 20_000, 400_000


def t_pool(rng, n, nu):
    x = rng.standard_t(nu, n)
    return (x - x.mean()) / x.std()


class MGF:
    """log m(s) = log E_pool exp(s z), tabulated on a grid of s and interpolated."""

    def __init__(self, pool):
        self.s = np.linspace(0.0, 0.12, 241)
        self.lm = np.array([np.log(np.mean(np.exp(s * pool))) for s in self.s])

    def __call__(self, s):
        return np.interp(s, self.s, self.lm)


def simulate_history(rng, pool, p, n):
    z = pool[rng.integers(0, pool.size, n)]
    h = np.empty(n + 1); h[0] = p["omega"] / (1 - p["alpha"] - p["gamma"] / 2 - p["beta"])
    r = np.empty(n)
    for k in range(n):
        r[k] = np.sqrt(h[k]) * z[k]
        h[k + 1] = p["omega"] + (p["alpha"] + p["gamma"] * (z[k] < 0)) * h[k] * z[k] ** 2 + p["beta"] * h[k]
    return r, h[-1]


def forward_paths(z, p, h0, c, mgf, keep_h=False):
    """z: (n_paths, n_steps) innovations. Returns S (n_paths, n_steps+1) and optionally h."""
    n_paths, n = z.shape
    h = np.full(n_paths, h0)
    lnS = np.full(n_paths, np.log(S0))
    S = np.empty((n_paths, n + 1)); S[:, 0] = S0
    H = np.empty((n_paths, n + 1)) if keep_h else None
    if keep_h: H[:, 0] = h0
    for k in range(n):
        s = c * np.sqrt(h)
        lnS = lnS + s * z[:, k] - mgf(s) + R * DT
        h = p["omega"] + (p["alpha"] + p["gamma"] * (z[:, k] < 0)) * h * z[:, k] ** 2 + p["beta"] * h
        S[:, k + 1] = np.exp(lnS)
        if keep_h: H[:, k + 1] = h
    return S, H


def truth_prices(rng, pool, h0, mgf):
    n = int(round(max(MATS) / DT))
    acc = np.zeros(len(GRID)); done = 0
    for _ in range(MTRUTH // 50_000):
        z = pool[rng.integers(0, pool.size, (50_000, n))]
        S, _ = forward_paths(z, TRUE, h0, 1.0, mgf)
        for i, (T, K, c) in enumerate(GRID):
            ST = S[:, int(round(T / DT))]
            acc[i] += (np.maximum(ST - K, 0) if c else np.maximum(K - ST, 0)).sum()
        done += 50_000
    disc = np.array([np.exp(-R * T) for T, K, c in GRID])
    return disc * acc / done


def basis2(lx, lh, two_d):
    a = (lx - lx.mean()) / (lx.std() + 1e-12)
    if not two_d:
        V = np.vander(a, 5, increasing=True)
    else:
        b = (lh - lh.mean()) / (lh.std() + 1e-12)
        V = np.column_stack([np.ones_like(a), a, b, a * a, a * b, b * b, a ** 3, a * a * b, a * b * b, b ** 3])
    return np.linalg.qr(V)[0]


def hmc_prices(S, H, two_d):
    t = np.arange(S.shape[1]) * DT
    X = S * np.exp(-R * t)[None, :]
    out = np.empty(len(GRID))
    for T in MATS:
        idx = [i for i, g in enumerate(GRID) if g[0] == T]
        nT = int(round(T / DT))
        V = np.column_stack([np.exp(-R * T) * (np.maximum(S[:, nT] - GRID[i][1], 0) if GRID[i][2] else np.maximum(GRID[i][1] - S[:, nT], 0)) for i in idx])
        for k in range(nT - 1, -1, -1):
            dX = (X[:, k + 1] - X[:, k])[:, None]
            if k == 0:
                out[idx] = np.linalg.lstsq(np.hstack([np.ones_like(dX), dX]), V, rcond=None)[0][0]
                break
            B = basis2(np.log(X[:, k]), np.log(H[:, k]), two_d)
            coef = np.linalg.lstsq(np.hstack([B, B * dX]), V, rcond=None)[0]
            V = B @ coef[: B.shape[1]]
    return out


def run_seed(seed, true_pool, true_mgf):
    rng = np.random.default_rng(31_000 + seed)
    r_hist, h0_true = simulate_history(rng, true_pool, TRUE, NHIST)
    am = arch_model(100 * r_hist, mean="Zero", vol="GARCH", p=1, o=1, q=1, dist="t").fit(disp="off")
    pr = am.params
    est = dict(omega=pr["omega"] / 1e4, alpha=pr["alpha[1]"], gamma=pr["gamma[1]"], beta=pr["beta[1]"])
    h0_est = am.forecast(horizon=1, reindex=False).variance.values[-1, 0] / 1e4
    zres = np.asarray(am.std_resid); zres = zres[np.isfinite(zres)]
    zres = (zres - zres.mean()) / zres.std()
    mkt = truth_prices(rng, true_pool, h0_true, true_mgf)
    ivm = np.array([cg.bs_iv(p, K, T, c) for p, (T, K, c) in zip(mkt, GRID)])
    w = np.array([1 / cg.bs_vega(K, T, s) ** 2 for (T, K, c), s in zip(GRID, ivm)])
    mgf_est = MGF(zres)
    n = int(round(max(MATS) / DT))
    zf = zres[rng.integers(0, zres.size, (M, n))]  # FHS draws, fixed
    res = {}
    for two_d in (True, False):
        cache = {}

        def loss(c):
            if c not in cache:
                S, H = forward_paths(zf, est, h0_est, c, mgf_est, keep_h=True)
                p = hmc_prices(S, H, two_d)
                cache[c] = (p, np.sum(w * (p - mkt) ** 2))
            return cache[c][1]

        opt = minimize_scalar(loss, bounds=(0.6, 1.6), method="bounded", options={"xatol": 1e-4})
        p = cache[opt.x][0]
        ivf = np.array([cg.bs_iv(pp, K, T, c) if pp > 0 else np.nan for pp, (T, K, c) in zip(p, GRID)])
        res[two_d] = (opt.x, 100 * np.sqrt(np.nanmean((ivf - ivm) ** 2)))
    row = [seed, est["omega"], est["alpha"], est["gamma"], est["beta"], pr["nu"], h0_true, h0_est,
           res[True][0], res[True][1], res[False][0], res[False][1]]
    print(seed, {k: round(v, 4) for k, v in est.items()}, round(pr["nu"], 2), f"h0 {h0_true:.2e}/{h0_est:.2e}",
          "2D", round(res[True][0], 4), round(res[True][1], 3), "1D", round(res[False][0], 4), round(res[False][1], 3), flush=True)
    return row


if __name__ == "__main__":
    seeds = [int(s) for s in sys.argv[1].split(",")]
    pool = t_pool(np.random.default_rng(777), 1_000_000, TRUE["nu"])
    mgf = MGF(pool)
    rows = [run_seed(s, pool, mgf) for s in seeds]
    with open(f"results_g1_gjr_fhs_{sys.argv[2]}.csv", "w", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(["seed", "omega_hat", "alpha_hat", "gamma_hat", "beta_hat", "nu_hat", "h0_true", "h0_hat",
                     "c_hat_2d", "iv_rmse_2d", "c_hat_1d", "iv_rmse_1d"])
        wr.writerows(rows)
