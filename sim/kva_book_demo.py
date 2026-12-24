"""Use (f): capital valuation adjustment at book level. Design written before running:
projects/tail-capital-kva-book-design.md (2026-12-24). Descriptive: no hypothesis, no decision rule.
World, hedge family D, LP and out-of-sample ES imported from uses_demo.py. One maturity (1 year), 8 options,
three books (one unit per option, sold = +1, bought = -1), seeds 91000 + s. Added after the design, as a check of the
allocation proposition only: contributions k_i = E[W* H_i] - E[H_i] from the LP multipliers of the book (fit sample).
Usage: python3 kva_book_demo.py a-b"""
import sys
import numpy as np
import pandas as pd
from scipy.optimize import linprog
from scipy.sparse import hstack, eye, csr_matrix
import uses_demo as u

T, H_OWN = 1.0, 0.08
OPT = [g for g in u.GRID if g[0] == T]
assert [g[1] for g in OPT] == [70, 75, 85, 95, 105, 115, 125, 140]
BOOKS = {"L1_all_sold": [1] * 8, "L2_spreads": [-1, -1, 1, 1, 1, 1, -1, -1], "L3_puts_sold_calls_bought": [1] * 4 + [-1] * 4}
NEW = 3  # the 95 put


def solve(G, H):
    n, p = G.shape
    c = np.r_[G.mean(0), 1.0, np.full(n, 1 / ((1 - u.ALPHA) * n))]
    A = hstack([csr_matrix(-G), csr_matrix(-np.ones((n, 1))), -eye(n)]).tocsr()
    r = linprog(c, A_ub=A, b_ub=-H, bounds=[(None, None)] * (p + 1) + [(0, None)] * n, method="highs")
    assert r.status == 0, r.message
    return r.x[:p], r.fun - H.mean(), -r.ineqlin.marginals  # hedge, in-sample capital, W/n


def cap(G, H):
    n = u.NTR
    a, ins, w = solve(G[:n], H[:n])
    L = H[n:] - G[n:] @ a
    return u.es_ru(L) - L.mean(), ins, w


a, b = map(int, sys.argv[1].split("-"))
R1, R2, R3 = [], [], []
for s in range(a, b + 1):
    S = u.paths(np.random.default_rng(91_000 + s), 20_000, u.P0)
    G = u.family(S, T)
    H = np.column_stack([u.payoff(S, T, K, c) for _, K, c in OPT])
    alone = {(i, q): cap(G, q * H[:, i])[:2] for i in range(8) for q in (1, -1)}
    for bk, q in BOOKS.items():
        q = np.array(q); HB = H @ q
        N, Ni, w = cap(G, HB)
        S_, Si = (sum(alone[i, q[i]][j] for i in range(8)) for j in (0, 1))
        R1.append([s, bk, S_, N, 1 - N / S_, H_OWN * T * S_, H_OWN * T * N, Si, Ni])
        for i in range(8):
            hi = q[i] * H[: u.NTR, i]
            R3.append([s, bk, OPT[i][1], q[i], w @ hi - hi.mean(), alone[i, q[i]][1], Ni])
        for side in (1, -1):
            N2, N2i, _ = cap(G, HB + side * H[:, NEW])
            R2.append([s, bk, "sell" if side == 1 else "buy", N2 - N, alone[NEW, side][0], N2i - Ni, alone[NEW, side][1]])
    print(s, flush=True)
pd.DataFrame(R1, columns="seed book sum_alone book_cap reduction kva_sum kva_book sum_alone_fit book_cap_fit".split()).to_csv(f"results_kva_books_{a}_{b}.csv", index=False)
pd.DataFrame(R2, columns="seed book side incremental alone incremental_fit alone_fit".split()).to_csv(f"results_kva_trade_{a}_{b}.csv", index=False)
pd.DataFrame(R3, columns="seed book K q contribution alone_fit book_cap_fit".split()).to_csv(f"results_kva_alloc_{a}_{b}.csv", index=False)
