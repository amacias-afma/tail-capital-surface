"""Remediation run C (pre-registered: projects/tail-capital-remediation-run-c.md, 2026-12-16 17:00).
Changes vs validate_tail_capital.py: cross-fitted HMC fair value; hedge family common to all strikes of a
maturity (const + BS deltas sigma 0.20 at anchors F exp(z 0.2 sqrt T), z in {-2,-1,0,1}, + BS deltas at ATMF
with sigma 0.12 and 0.32; GJR adds the conditional-vol delta at ATMF); LP minimises ES - sample mean;
out-of-sample ES by the Rockafellar-Uryasev tail integral; h <= 1/T_max; static-arbitrage check.
Usage: python3 tc_run_c.py V1|V2|V2b|V2E 0-9        python3 tc_run_c.py C1 W1|W2 0-9"""
import csv
import sys
import numpy as np
from scipy.optimize import linprog, minimize_scalar
from scipy.interpolate import CubicSpline
from scipy.sparse import hstack, eye, csr_matrix
from scipy.special import ndtr
import calibrate_hmc_grid as cg
from diag_b1_hmc_crossfit import crossfit

ALPHA, NTRAIN, H_TRUE = 0.975, 8_000, 0.12
GRID, MATS, R, S0 = cg.GRID, cg.MATS, cg.R, cg.S0
TB0 = dict(cg.TRUE_B)
TVEC = np.array([g[0] for g in GRID])
HMAX = 1 / max(MATS)
ANCH_Z, ANCH_S, ATM_S = (-2, -1, 0, 1), 0.20, (0.12, 0.32)
SGRID_FACTORS = np.array([0.8, 0.9, 1.0, 1.1, 1.2])


def es_ru(L):
    L = np.sort(L); n = L.size; k = (1 - ALPHA) * n; m = int(np.floor(k))
    top = L[n - m:].sum() + ((k - m) * L[n - m - 1] if k > m else 0.0)
    return top / k


def es_lp(G, H):
    n, p = G.shape
    c = np.zeros(p + 1 + n); c[:p] = G.mean(0); c[p] = 1.0; c[p + 1:] = 1.0 / ((1 - ALPHA) * n)
    A = hstack([csr_matrix(-G), csr_matrix(-np.ones((n, 1))), -eye(n)]).tocsr()
    res = linprog(c, A_ub=A, b_ub=-H, bounds=[(None, None)] * (p + 1) + [(0, None)] * n, method="highs")
    assert res.status == 0, res.message
    return res.x[:p]


def basis_gains(S, t, DT, T, Hcond=None):
    """Gains of the common hedge family for maturity T (shape M x p)."""
    nT = int(round(T / DT))
    X = S * np.exp(-R * t)[None, :]
    dX = np.diff(X[:, : nT + 1], axis=1)
    tau = (T - t[:nT])[None, :]
    Sk = S[:, :nT]
    F = S0 * np.exp(R * T)
    cols = [dX.sum(1)]
    specs = [(F * np.exp(z * 0.2 * np.sqrt(T)), np.full((1, 1), ANCH_S)) for z in ANCH_Z]
    specs += [(F, np.full((1, 1), s)) for s in ATM_S]
    if Hcond is not None:
        specs.append((F, np.sqrt(Hcond[:, :nT] / DT)))
    for K, s in specs:
        d1 = (np.log(Sk / K) + (R + 0.5 * s * s) * tau) / (s * np.sqrt(tau))
        cols.append((ndtr(d1) * dX).sum(1))
    return np.column_stack(cols)


def loadings(S, t, DT, Hcond=None, want_var=False):
    cap = np.empty(len(GRID)); var = np.empty(len(GRID))
    for T in MATS:
        G = basis_gains(S, t, DT, T, Hcond)
        nT = int(round(T / DT))
        for i in [i for i, g in enumerate(GRID) if g[0] == T]:
            _, K, call = GRID[i]
            H = np.exp(-R * T) * (np.maximum(S[:, nT] - K, 0) if call else np.maximum(K - S[:, nT], 0))
            a = es_lp(G[:NTRAIN], H[:NTRAIN])
            L = H[NTRAIN:] - G[NTRAIN:] @ a
            cap[i] = es_ru(L) - L.mean()
            if want_var:
                A = np.column_stack([np.ones(NTRAIN), G[:NTRAIN]])
                b = np.linalg.lstsq(A, H[:NTRAIN], rcond=None)[0]
                var[i] = np.var(H[NTRAIN:] - np.column_stack([np.ones(S.shape[0] - NTRAIN), G[NTRAIN:]]) @ b)
    return (cap, var) if want_var else cap


def theta(model, s):
    return [s] if model == "gbm" else [s, TB0["mu"], TB0["delta"]]


def iv(p):
    return np.array([cg.bs_iv(q, K, T, c) if q > 0 else np.nan for q, (T, K, c) in zip(p, GRID)])


def arb_violations(C, tol=0.0):
    """Count discrete static-arbitrage violations per maturity on the 8-strike grid (calls+puts mapped to calls
    by parity): negative butterflies (convexity) and slopes outside [-e^{-rT}, 0]."""
    n = 0
    for T in MATS:
        idx = sorted([i for i, g in enumerate(GRID) if g[0] == T], key=lambda i: GRID[i][1])
        K = np.array([GRID[i][1] for i in idx])
        call = np.array([C[i] if GRID[i][2] else C[i] + S0 - np.exp(-R * T) * GRID[i][1] for i in idx])
        sl = np.diff(call) / np.diff(K)
        n += int(np.sum(sl > tol)) + int(np.sum(sl < -np.exp(-R * T) - tol)) + int(np.sum(np.diff(sl) < -tol))
    return n


def fit(D, model, mkt, w, s0):
    sgrid = s0 * SGRID_FACTORS
    capg = np.array([loadings(cg.paths(D, model, theta(model, s)), D.t, cg.DT) for s in sgrid])
    spl = CubicSpline(sgrid, capg, axis=0)
    cache = {}

    def EH(s):
        if s not in cache:
            cache[s] = crossfit(cg.paths(D, model, theta(model, s)), D.t)
        return cache[s]

    def parts(s):
        e = EH(s); x = TVEC * spl(s); r = mkt - e
        h = min(HMAX, max(0.0, np.sum(w * r * x) / np.sum(w * x * x)))
        return e, x, h, np.sum(w * (r - h * x) ** 2)

    res = minimize_scalar(lambda s: parts(s)[3], bounds=(sgrid[0], sgrid[-1]), method="bounded", options={"xatol": 1e-6})
    s = res.x; e, x, h, _ = parts(s)
    eps = 1e-3
    Js = (EH(s + eps) + h * TVEC * spl(s + eps) - e - h * x) / eps
    corr = np.sum(w * Js * x) / np.sqrt(np.sum(w * Js * Js) * np.sum(w * x * x))
    fitted = e + h * x
    at_bound = bool(min(s - sgrid[0], sgrid[-1] - s) < 1e-3 * s0)
    return s, h, corr, np.sum(w * x * x), iv(fitted), at_bound, h >= HMAX - 1e-12, arb_violations(fitted)


def esscher_params():
    from diag_b2_b3 import esscher
    _, lam, mu = esscher()
    return lam, mu


def market(case):
    if case == "V1":
        return np.array([cg.bs(K, T, 0.20, c) for T, K, c in GRID]), None
    lam, mu = (TB0["lam"], TB0["mu"]) if case != "V2E" else esscher_params()
    EH = np.array([cg.merton(K, T, c, TB0["sigma"], lam, mu, TB0["delta"]) for T, K, c in GRID])
    cg.M = NTRAIN + 60_000; cg.TRUE_B["lam"] = lam
    D = cg.Draws(424_243)
    cap = loadings(cg.paths(D, "merton", [TB0["sigma"], mu, TB0["delta"]]), D.t, cg.DT)
    cg.M = 20_000; cg.TRUE_B["lam"] = TB0["lam"]
    del D
    mkt = EH + H_TRUE * TVEC * cap
    with open(f"results_c_market_{case}.csv", "w", newline="") as f:
        wr = csv.writer(f); wr.writerow(["T", "K", "type", "EH", "cap_true", "mkt"])
        for (T, K, c), e, cp, m in zip(GRID, EH, cap, mkt):
            wr.writerow([round(T, 4), K, "call" if c else "put", e, cp, m])
    return mkt, arb_violations(mkt)


def run(case, seeds):
    mkt, arb_mkt = market(case)
    model = {"V1": "gbm", "V2": "merton", "V2b": "gbm", "V2E": "merton"}[case]
    ivm = iv(mkt)
    w = np.array([1 / cg.bs_vega(K, T, s) ** 2 for (T, K, c), s in zip(GRID, ivm)])
    i1y = [i for i, g in enumerate(GRID) if g[0] == 1.0]
    atm = min(i1y, key=lambda i: abs(GRID[i][1] - S0 * np.exp(R)))
    s0 = np.sqrt(2 * np.pi) * mkt[atm] / S0
    rows = []
    for s in seeds:
        D = cg.Draws(80_000 + s)
        sh, hh, corr, info, ivf, ab, hb, arb = fit(D, model, mkt, w, s0)
        rmse = 100 * np.sqrt(np.nanmean((ivf - ivm) ** 2))
        rows.append([case, s, sh, hh, corr, info, rmse, s0, int(ab), int(hb), arb, arb_mkt])
        print(case, s, round(sh, 5), round(hh, 4), round(corr, 3), round(rmse, 3), int(ab), int(hb), arb, flush=True)
    with open(f"results_c_{case}_{seeds[0]}_{seeds[-1]}.csv", "w", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(["case", "seed", "sigma_hat", "h_hat", "corr_Jsigma_Jh", "info_h", "iv_rmse_volpts", "sigma0",
                     "at_sigma_bound", "at_h_bound", "arb_violations_fit", "arb_violations_market"])
        wr.writerows(rows)


def run_c1(world, seeds):
    import g1_gjr_fhs as g1
    NTE = 60_000
    if world == "W1":
        cg.M = NTRAIN + NTE
        EH = np.array([cg.merton(K, T, c, TB0["sigma"], TB0["lam"], TB0["mu"], TB0["delta"]) for T, K, c in GRID])
    else:
        pool = g1.t_pool(np.random.default_rng(777), 1_000_000, 7.0); mgf = g1.MGF(pool)
        h0 = g1.TRUE["omega"] / (1 - g1.TRUE["alpha"] - g1.TRUE["gamma"] / 2 - g1.TRUE["beta"])
        EH = g1.truth_prices(np.random.default_rng(49_999), pool, h0, mgf)
    rows = []
    for s in seeds:
        if world == "W1":
            D = cg.Draws(81_000 + s)
            cap, var = loadings(cg.paths(D, "merton", [TB0["sigma"], TB0["mu"], TB0["delta"]]), D.t, cg.DT, want_var=True)
            del D
        else:
            rng = np.random.default_rng(81_000 + s)
            z = pool[rng.integers(0, pool.size, (NTRAIN + NTE, int(round(max(MATS) / g1.DT))))]
            S, Hc = g1.forward_paths(z, g1.TRUE, h0, 1.0, mgf, keep_h=True)
            cap, var = loadings(S, np.arange(S.shape[1]) * g1.DT, g1.DT, Hcond=Hc, want_var=True)
            del S, Hc, z
        for h in (0.12, 0.02):
            ces = h * TVEC * cap
            iv_es = iv(EH + ces)
            w = 1 / np.array([cg.bs_vega(K, T, v) for (T, K, c), v in zip(GRID, iv_es)]) ** 2
            for form, x in (("var", var), ("Tvar", TVEC * var), ("sd", np.sqrt(var)), ("Tsd", TVEC * np.sqrt(var))):
                k = np.sum(w * ces * x) / np.sum(w * x * x)
                iv_v = iv(EH + k * x)
                for i, (T, K, c) in enumerate(GRID):
                    rows.append([world, s, h, form, round(T, 4), K, "call" if c else "put", EH[i], cap[i], var[i], k,
                                 100 * (iv_es[i] - iv_v[i]), np.nan])
        print(world, s, flush=True)
    with open(f"results_cC1_{world}_{seeds[0]}_{seeds[-1]}.csv", "w", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(["world", "seed", "h", "var_form", "T", "K", "type", "EH", "cap", "var", "kappa", "dIV_fit", "dIV_atm"])
        wr.writerows(rows)


if __name__ == "__main__":
    if sys.argv[1] == "C1":
        a, b = map(int, sys.argv[3].split("-")); run_c1(sys.argv[2], list(range(a, b + 1)))
    else:
        a, b = map(int, sys.argv[2].split("-")); run(sys.argv[1], list(range(a, b + 1)))
