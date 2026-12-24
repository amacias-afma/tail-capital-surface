"""Uses demo (U2, U3) for the section "What the reading is for". Written 2026-12-22 before running.
Illustrative and descriptive: no hypothesis, no decision rule. Self-contained (does not import earlier modules).

World: Merton jump-diffusion, reference measure P0 = (sigma 0.15, lamJ 0.5, muJ -0.12, dJ 0.10), drift-shift
martingale rule, r = 3%, S0 = 100, dt = 1/120. Grid: 5 maturities x 8 OTM strikes (as in the paper).
ES at 97.5%, LP fit on 8,000 paths (objective ES - sample mean), capital measured out of sample on the
rest by the Rockafellar-Uryasev tail integral. Desk runs: 20,000 paths, 10 seeds (90000 + s); median and IQR.

U3 "what a hedge is worth": irreducible tail capital Cap* of each option under five hedge sets
  A none; B static position in the underlying; C the 7-function delta family rebalanced monthly (every 10
  steps); D the same family rebalanced every step (the family of the remediation run); E = D plus static
  positions in two options of the same maturity (the grid put nearest z = -1 and the grid call nearest
  z = +1), entered at their P0 fair value (so gains have zero mean; the instruments' own charge is ignored:
  an upper bound on their value). Value of a hedge set = h T (Cap*_A - Cap*_set), with h = 0.12, in price
  and in implied-vol points.
U2 "sell or not": per-option implied return on tail capital  h_K = (C_mkt - E^{P0}[H]) / (T Cap*_K,D)
  read by a desk with reference P0 and hedge set D, in two markets with 68,000-path true capital:
  M1 pure capital: Merton(P0) fair value + 0.12 T Cap*;  M2 capital + crash premium: the same construction
  under the Esscher-corrected jump law (physical drift 8%) -- the desk still reads it with P0.
  Compared with an own cost of capital of 0.08: margin (h_K - 0.08) T Cap*_K per option.
Usage: python3 uses_demo.py markets | python3 uses_demo.py desk a-b
"""
import csv
import sys
from math import factorial
import numpy as np
from scipy.optimize import brentq, linprog
from scipy.sparse import hstack, eye, csr_matrix
from scipy.special import ndtr

S0, R, DT, ALPHA, NTR = 100.0, 0.03, 1 / 120, 0.975, 8_000
MATS = [1 / 12, 0.25, 0.5, 1.0, 2.0]
ZS = [-2, -1.5, -1, -0.5, 0, 0.5, 1, 1.5]
P0 = dict(sigma=0.15, lam=0.5, mu=-0.12, delta=0.10)
H_MKT, H_OWN, MU_PHYS = 0.12, 0.08, 0.08
assert all(abs(T / DT - round(T / DT)) < 1e-9 for T in MATS)


def grid():
    out = []
    for T in MATS:
        F = S0 * np.exp(R * T)
        step = 2.5 if T <= 0.5 else 5.0
        for K in sorted({round(F * np.exp(z * 0.20 * np.sqrt(T)) / step) * step for z in ZS}):
            out.append((T, K, K >= F))
    return out


GRID = grid()
TVEC = np.array([g[0] for g in GRID])


def bs(K, T, s, call):
    d1 = (np.log(S0 / K) + (R + 0.5 * s * s) * T) / (s * np.sqrt(T)); d2 = d1 - s * np.sqrt(T)
    c = S0 * ndtr(d1) - K * np.exp(-R * T) * ndtr(d2)
    return c if call else c - S0 + K * np.exp(-R * T)


def bs_iv(p, K, T, call):
    return brentq(lambda s: bs(K, T, s, call) - p, 1e-4, 3.0)


def merton(K, T, call, p):
    """Merton (1976) series under the martingale measure with jump law (lam, mu, delta)."""
    kappa = np.exp(p["mu"] + 0.5 * p["delta"] ** 2) - 1
    lp = p["lam"] * (1 + kappa); tot = 0.0
    for n in range(60):
        sn = np.sqrt(p["sigma"] ** 2 + n * p["delta"] ** 2 / T)
        rn = R - p["lam"] * kappa + n * np.log(1 + kappa) / T
        w = np.exp(-lp * T) * (lp * T) ** n / factorial(n)
        d1 = (np.log(S0 / K) + (rn + 0.5 * sn ** 2) * T) / (sn * np.sqrt(T)); d2 = d1 - sn * np.sqrt(T)
        tot += w * (S0 * ndtr(d1) - K * np.exp(-rn * T) * ndtr(d2))
    return tot if call else tot - S0 + K * np.exp(-R * T)


def esscher():
    s, lam, m, d = P0["sigma"], P0["lam"], P0["mu"], P0["delta"]
    b = MU_PHYS - 0.5 * s * s - lam * (np.exp(m + 0.5 * d * d) - 1)
    psi = lambda u: u * b + 0.5 * s * s * u * u + lam * (np.exp(u * m + 0.5 * u * u * d * d) - 1)
    th = brentq(lambda t: psi(t + 1) - psi(t) - R, -20, 20)
    return dict(sigma=s, lam=lam * np.exp(th * m + 0.5 * th * th * d * d), mu=m + th * d * d, delta=d)


def paths(rng, n, p):
    nst = int(round(max(MATS) / DT))
    kappa = np.exp(p["mu"] + 0.5 * p["delta"] ** 2) - 1
    N = rng.poisson(p["lam"] * DT, (n, nst))
    inc = (R - p["lam"] * kappa - 0.5 * p["sigma"] ** 2) * DT + p["sigma"] * np.sqrt(DT) * rng.standard_normal((n, nst)) \
        + p["mu"] * N + p["delta"] * np.sqrt(N) * rng.standard_normal((n, nst))
    lnS = np.log(S0) + np.concatenate([np.zeros((n, 1)), np.cumsum(inc, 1)], 1)
    return np.exp(lnS)


def es_ru(L):
    L = np.sort(L); n = L.size; k = (1 - ALPHA) * n; m = int(np.floor(k))
    return (L[n - m:].sum() + ((k - m) * L[n - m - 1] if k > m else 0.0)) / k


def es_lp(G, H):
    n, p = G.shape
    c = np.zeros(p + 1 + n); c[:p] = G.mean(0); c[p] = 1.0; c[p + 1:] = 1.0 / ((1 - ALPHA) * n)
    A = hstack([csr_matrix(-G), csr_matrix(-np.ones((n, 1))), -eye(n)]).tocsr()
    res = linprog(c, A_ub=A, b_ub=-H, bounds=[(None, None)] * (p + 1) + [(0, None)] * n, method="highs")
    assert res.status == 0, res.message
    return res.x[:p]


def cap_of(G, H):
    if G is None:
        L = H[NTR:]
    else:
        L = H[NTR:] - G[NTR:] @ es_lp(G[:NTR], H[:NTR])
    return es_ru(L) - L.mean()


def payoff(S, T, K, call):
    ST = S[:, int(round(T / DT))]
    return np.exp(-R * T) * (np.maximum(ST - K, 0) if call else np.maximum(K - ST, 0))


def family(S, T, every=1):
    """Gains of const + BS deltas (sigma 0.20) at anchors F exp(z 0.2 sqrt T), z in {-2,-1,0,1}, + BS deltas at
    the forward with sigma 0.12 and 0.32. 'every' = rebalancing interval in steps."""
    nT = int(round(T / DT)); t = np.arange(nT + 1) * DT
    X = S[:, : nT + 1] * np.exp(-R * t)[None, :]
    dX = np.diff(X, axis=1)
    kk = (np.arange(nT) // every) * every
    Sk = S[:, kk]; tau = (T - t[kk])[None, :]
    F = S0 * np.exp(R * T)
    cols = [dX.sum(1)]
    for K, s in [(F * np.exp(z * 0.2 * np.sqrt(T)), 0.20) for z in (-2, -1, 0, 1)] + [(F, 0.12), (F, 0.32)]:
        d1 = (np.log(Sk / K) + (R + 0.5 * s * s) * tau) / (s * np.sqrt(tau))
        cols.append((ndtr(d1) * dX).sum(1))
    return np.column_stack(cols)


def instruments(T):
    F = S0 * np.exp(R * T)
    ks = [g for g in GRID if g[0] == T]
    put = min([g for g in ks if not g[2]], key=lambda g: abs(g[1] - F * np.exp(-0.2 * np.sqrt(T))))
    call = min([g for g in ks if g[2]], key=lambda g: abs(g[1] - F * np.exp(0.2 * np.sqrt(T))))
    return put, call


def hedge_sets(S, T, p):
    D = family(S, T)
    inst = np.column_stack([payoff(S, T, K, c) - merton(K, T, c, p) for _, K, c in instruments(T)])
    return {"A": None, "B": D[:, :1], "C": family(S, T, every=10), "D": D, "E": np.hstack([D, inst])}


def run_markets():
    rows = []
    for name, p in (("M1", P0), ("M2", esscher())):
        S = paths(np.random.default_rng(424_250 + (name == "M2")), NTR + 60_000, p)
        for T in MATS:
            G = family(S, T)
            for (_, K, c) in [g for g in GRID if g[0] == T]:
                H = payoff(S, T, K, c); EH = merton(K, T, c, p)
                cap = cap_of(G, H)
                rows.append([name, round(T, 4), K, "call" if c else "put", EH, H.mean(), cap, EH + H_MKT * T * cap])
        print(name, {k: round(v, 4) for k, v in p.items()}, flush=True)
    with open("results_uses_markets.csv", "w", newline="") as f:
        wr = csv.writer(f); wr.writerow(["market", "T", "K", "type", "EH_formula", "EH_mc", "cap_true", "price"]); wr.writerows(rows)


def run_desk(a, b):
    import pandas as pd
    mk = pd.read_csv("results_uses_markets.csv")
    r3, r2 = [], []
    for s in range(a, b + 1):
        S = paths(np.random.default_rng(90_000 + s), 20_000, P0)
        for T in MATS:
            sets = hedge_sets(S, T, P0)
            for (_, K, c) in [g for g in GRID if g[0] == T]:
                H = payoff(S, T, K, c); EH = merton(K, T, c, P0); typ = "call" if c else "put"
                caps = {v: cap_of(G, H) for v, G in sets.items()}
                for v, cp in caps.items():
                    r3.append([s, round(T, 4), K, typ, v, EH, cp])
                for m in ("M1", "M2"):
                    price = mk[(mk.market == m) & (np.isclose(mk["T"], round(T, 4))) & (mk.K == K) & (mk.type == typ)].price.iloc[0]
                    r2.append([s, m, round(T, 4), K, typ, EH, caps["D"], price, (price - EH) / (T * caps["D"])])
        print("seed", s, flush=True)
    for name, rows, hdr in (("hedgevalue", r3, ["seed", "T", "K", "type", "hedge_set", "EH", "cap"]),
                            ("impliedh", r2, ["seed", "market", "T", "K", "type", "EH_desk", "cap_desk", "price", "h_K"])):
        with open(f"results_uses_{name}_{a}_{b}.csv", "w", newline="") as f:
            wr = csv.writer(f); wr.writerow(hdr); wr.writerows(rows)


if __name__ == "__main__":
    if sys.argv[1] == "markets":
        run_markets()
    else:
        a, b = map(int, sys.argv[2].split("-")); run_desk(a, b)
