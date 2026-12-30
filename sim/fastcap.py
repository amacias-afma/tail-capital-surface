"""Fast versions of tc_run_c.loadings and diag_b1_hmc_crossfit.crossfit for any strike grid; checked against the originals.
Build: gcc -O3 -march=native -ffast-math -shared -fPIC fastcf.c -o /tmp/fastcf.so -lm"""
import ctypes
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csc_matrix, hstack, eye
from scipy.special import ndtr
import calibrate_hmc_grid as cg

_l = ctypes.CDLL("/tmp/fastcf.so"); _d = np.ctypeslib.ndpointer(np.float64, flags="C")
_l.crossfit.argtypes = [_d, _d, _d, ctypes.c_int, ctypes.c_int, ctypes.c_int, _d]; _l.crossfit.restype = None
R, S0, DT, MATS, ALPHA, NTR = cg.R, cg.S0, cg.DT, cg.MATS, .975, 8000


def payoff(ST, T, K, call):
    return np.exp(-R * T) * (np.maximum(ST - K, 0) if call else np.maximum(K - ST, 0))


def crossfit(lnS, grid):
    """lnS: M x (n+1) log price."""
    t = np.arange(lnS.shape[1]) * DT; L = np.ascontiguousarray((lnS - R * t).T); X = np.exp(L); out = np.empty(len(grid))
    for T in MATS:
        i = [j for j, g in enumerate(grid) if g[0] == T]; n = int(round(T / DT)); ST = np.exp(lnS[:, n])
        pay = np.ascontiguousarray(np.array([payoff(ST, *grid[j]) for j in i])); o = np.empty(len(i))
        _l.crossfit(L, X, pay, X.shape[1], n, len(i), o); out[i] = o
    return out


def es_fit(G, H):
    """argmin ES(H - G a) + mean(G) a by row generation: same LP optimum as tc_run_c.es_lp."""
    n, p = G.shape; k = 1 / ((1 - ALPHA) * n); Gb = G.mean(0)
    A = np.column_stack([np.ones(n), G]); r = H - A @ np.linalg.lstsq(A, H, rcond=None)[0]
    on = np.zeros(n, bool); on[np.argpartition(r, -900)[-900:]] = True
    for _ in range(40):
        g, h = G[on], H[on]; m = len(h)
        # dual: max h'y  s.t. g'y = Gb, 1'y = 1, 0 <= y <= k
        res = linprog(-h, A_eq=np.vstack([g.T, np.ones(m)]), b_eq=np.r_[Gb, 1.0], bounds=(0, k), method="highs-ds")
        if res.status != 0:
            on[np.argpartition(r, -min(n - 1, 3 * on.sum()))[-min(n - 1, 3 * on.sum()):]] = True; continue
        x = -res.eqlin.marginals; a, tau = x[:p], x[p]
        v = (H - G @ a - tau > 1e-9) & ~on
        if not v.any():
            return a
        on |= v
    raise RuntimeError("row generation")


def gains(S, X, T, vol):
    n = int(round(T / DT)); dX = np.diff(X[:, :n + 1], axis=1); tau = (T - np.arange(n) * DT)[None]; F = S0 * np.exp(R * T); cols = [dX.sum(1)]
    lS = np.log(S[:, :n])
    for K, s in [(F * np.exp(z * vol * np.sqrt(T)), vol) for z in (-2, -1, 0, 1)] + [(F, .6 * vol), (F, 1.6 * vol)]:
        cols.append((ndtr((lS - np.log(K) + (R + .5 * s * s) * tau) / (s * np.sqrt(tau))) * dX).sum(1))
    return np.column_stack(cols)


def es_ru(L):
    L = np.sort(L); n = L.size; k = (1 - ALPHA) * n; m = int(np.floor(k))
    return (L[n - m:].sum() + ((k - m) * L[n - m - 1] if k > m else 0.0)) / k


def loadings(S, grid, vol, mats=MATS):
    X = S * np.exp(-R * DT * np.arange(S.shape[1])); cap = np.full(len(grid), np.nan)
    for T in mats:
        G = gains(S, X, T, vol); ST = S[:, int(round(T / DT))]
        for i, g in enumerate(grid):
            if g[0] == T:
                H = payoff(ST, *g); a = es_fit(G[:NTR], H[:NTR]); L = H[NTR:] - G[NTR:] @ a; cap[i] = es_ru(L) - L.mean()
    return cap
