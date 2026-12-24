"""C1: is the ES charge distinguishable from the variance charge (Garleanu-Pedersen-Poteshman 2009)?
Design: projects/tail-capital-es-vs-variance-design.md (2026-12-16, approved by the Lead before running).

Worlds: W1 Merton (sigma 0.15, lamJ 0.5, muJ -0.12, dJ 0.10), dt 1/120; W2 GJR-GARCH-t true parameters
(G1/G2), pool t(7), h0 = unconditional variance, dt 1/252. Grid 5 x 8 OTM, r = 3%.
Per option and seed: 8,000 fit + 60,000 test paths; common hedge family const + BS deltas 12/20/32%
(+ conditional-vol delta in W2). Cap* = ES - mean of the out-of-sample residual of the ES-LP hedge;
Var* = out-of-sample variance of the least-squares hedge residual. E[H]: Merton formula (W1),
400,000-path MC (W2; computed once, seed-independent).
Charges: ES h T Cap*, h = 0.12 (primary) and 0.02 (descriptive). Variance: kappa Var* (primary, GPP form)
and kappa T Var* (declared variant). kappa = 1/vega^2-weighted least squares fit of the variance charge
to the ES charge over the grid (best scale for the variance). Descriptive: kappa matching the 1Y option
nearest the forward.  Metric: dIV = IV(E[H] + ES charge) - IV(E[H] + variance charge), vol pts.
10 seeds (50000 + s).
RULE (fixed before running): per world and variance form, h = 0.12: distinguishable if >= 10 of 40
options have |median dIV| > 0.10 and, on those, IQR(dIV) < |median dIV|. Otherwise indistinguishable.
Disclosure: specifications = 2 worlds x 2 variance forms = 4.
"""
import csv
import sys
import numpy as np
from scipy.special import ndtr
import calibrate_hmc_grid as cg
import validate_tail_capital as vt
import g1_gjr_fhs as g1

NTR, NTE = 8_000, 60_000
HS = (0.12, 0.02)
GRID, MATS, R, S0 = cg.GRID, cg.MATS, cg.R, cg.S0
TB = cg.TRUE_B
TVEC = np.array([g[0] for g in GRID])


def loadings(S, DT, H=None):
    t = np.arange(S.shape[1]) * DT
    X = S * np.exp(-R * t)[None, :]
    cap, var = np.empty(len(GRID)), np.empty(len(GRID))
    for i, (T, K, call) in enumerate(GRID):
        nT = int(round(T / DT))
        dX = np.diff(X[:, : nT + 1], axis=1)
        tau = (T - t[:nT])[None, :]
        Sk = S[:, :nT]
        cols = [dX.sum(1)]
        svs = [np.full((1, 1), s) for s in vt.SVOLS] + ([np.sqrt(H[:, :nT] / DT)] if H is not None else [])
        for s in svs:
            d1 = (np.log(Sk / K) + (R + 0.5 * s * s) * tau) / (s * np.sqrt(tau))
            cols.append((ndtr(d1) * dX).sum(1))
        G = np.column_stack(cols)
        Hp = np.exp(-R * T) * (np.maximum(S[:, nT] - K, 0) if call else np.maximum(K - S[:, nT], 0))
        a = vt.es_lp(G[:NTR], Hp[:NTR])
        L = Hp[NTR:] - G[NTR:] @ a
        cap[i] = vt.es(L) - L.mean()
        A = np.column_stack([np.ones(NTR), G[:NTR]])
        b = np.linalg.lstsq(A, Hp[:NTR], rcond=None)[0]
        var[i] = np.var(Hp[NTR:] - np.column_stack([np.ones(NTE), G[NTR:]]) @ b)
    return cap, var


def iv(p):
    return np.array([cg.bs_iv(q, K, T, c) for q, (T, K, c) in zip(p, GRID)])


def run(world, seeds):
    if world == "W1":
        cg.M = NTR + NTE
        EH = np.array([cg.merton(K, T, c, TB["sigma"], TB["lam"], TB["mu"], TB["delta"]) for T, K, c in GRID])
    else:
        pool = g1.t_pool(np.random.default_rng(777), 1_000_000, 7.0); mgf = g1.MGF(pool)
        h0 = g1.TRUE["omega"] / (1 - g1.TRUE["alpha"] - g1.TRUE["gamma"] / 2 - g1.TRUE["beta"])
        EH = g1.truth_prices(np.random.default_rng(49_999), pool, h0, mgf)
    i1y = [i for i, g in enumerate(GRID) if g[0] == 1.0]
    atm = min(i1y, key=lambda i: abs(GRID[i][1] - S0 * np.exp(R)))
    rows = []
    for s in seeds:
        if world == "W1":
            D = cg.Draws(50_000 + s)
            cap, var = loadings(cg.paths(D, "merton", [TB["sigma"], TB["mu"], TB["delta"]]), cg.DT)
            del D
        else:
            rng = np.random.default_rng(50_000 + s)
            z = pool[rng.integers(0, pool.size, (NTR + NTE, int(round(max(MATS) / g1.DT))))]
            S, H = g1.forward_paths(z, g1.TRUE, h0, 1.0, mgf, keep_h=True)
            cap, var = loadings(S, g1.DT, H)
            del S, H, z
        for h in HS:
            ces = h * TVEC * cap
            iv_es = iv(EH + ces)
            w = 1 / np.array([cg.bs_vega(K, T, v) for (T, K, c), v in zip(GRID, iv_es)]) ** 2
            for form, x in (("var", var), ("Tvar", TVEC * var)):
                k = np.sum(w * ces * x) / np.sum(w * x * x)
                k_atm = ces[atm] / x[atm]
                iv_v = iv(EH + k * x); iv_va = iv(EH + k_atm * x)
                for i, (T, K, c) in enumerate(GRID):
                    rows.append([world, s, h, form, round(T, 4), K, "call" if c else "put", EH[i], cap[i], var[i],
                                 k, 100 * (iv_es[i] - iv_v[i]), 100 * (iv_es[i] - iv_va[i])])
        print(world, s, "cap", np.round(cap[:4], 3), "var", np.round(var[:4], 3), flush=True)
    with open(f"results_c1_{world}_{seeds[0]}_{seeds[-1]}.csv", "w", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(["world", "seed", "h", "var_form", "T", "K", "type", "EH", "cap", "var", "kappa", "dIV_fit", "dIV_atm"])
        wr.writerows(rows)


if __name__ == "__main__":
    w = sys.argv[1]; a, b = map(int, sys.argv[2].split("-"))
    run(w, list(range(a, b + 1)))
