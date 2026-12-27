"""Numerical checks of five statements added after the guided reading. Exploratory: they look for counterexamples, they prove nothing.
(1) calendar consistency, (2) dual on finite spaces, (3) adequacy bound, (4) bid curve not convex, (5) book capital and its allocation.
Usage: python3 check_new_results.py -> results_new_results_checks.csv"""
import numpy as np
import pandas as pd
from fractions import Fraction
from scipy.optimize import linprog

g = np.random.default_rng(20261226); out = []


def price(H, G, p, lam, al):
    """min over a of rho_lam(H - G a), by linear programming (a free, tau free, u >= 0)."""
    n, m = len(H), G.shape[1]; q = p * lam / (1 - al)
    c = np.r_[-(1 - lam) * (p @ G), lam, q]; A = np.c_[-G, -np.ones(n), -np.eye(n)]
    r = linprog(c, A_ub=A, b_ub=-H, bounds=[(None, None)] * (m + 1) + [(0, None)] * n)
    return (1 - lam) * (p @ H) + r.fun if r.status == 0 else np.nan


def dual(H, G, p, lam, al):
    r = linprog(-H * p, A_eq=np.r_[[p], (G * p[:, None]).T], b_eq=np.r_[1, np.zeros(G.shape[1])], bounds=[(1 - lam, 1 - lam + lam / (1 - al))] * len(p))
    return (-r.fun, r.x) if r.status == 0 else (np.nan, None)


def tree(moves=None):
    """Two-step martingale tree: states, probabilities, hedge gains with the second hedge chosen node by node."""
    X1, X2, p, node = [], [], [], []
    u = [-10., 0., 10.] if moves is not None or g.random() < .5 else [-10., 10.]
    for j, x in enumerate(u):
        d = moves[j] if moves is not None else float(g.choice([5, 10, 15, 20])); k = 2 if moves is not None else g.choice([2, 3])
        for y in ([-d, d] if k == 2 else [-d, 0., d]): X1.append(100 + x); X2.append(100 + x + y); p.append(1 / len(u) / k); node.append(j)
    X1, X2, p, node = map(np.array, (X1, X2, p, node))
    return X1, X2, p, np.c_[X1 - 100, np.array([(X2 - X1) * (node == j) for j in np.unique(node)]).T]


call = lambda X, K: np.maximum(X - K, 0)
# (1) nested family: the second-date hedge is the first-date hedge extended
v = w = n = 0
for _ in range(400):
    X1, X2, p, G = tree(); h, al, K = g.uniform(0, .5), g.uniform(.5, .97), g.uniform(85, 115)
    a, b = price(call(X1, K), G[:, :1], p, h, al), price(call(X2, K), G, p, 2 * h, al); n += 1; v += a > b + 1e-7
    d = dual(call(X2, K), G, p, 2 * h, al)[0]; w = max(w, abs(d - b))
out += [["calendar consistency, violations", n, v], ["dual minus primal, largest gap", n, w]]
# (3) several underlyings and maturities: S spans the volatility columns
v = n = 0
for _ in range(20000):
    m, k = 24, 6; x, S = g.uniform(.1, 1, m), np.zeros((m, k)); S[np.arange(m), np.arange(m) // 4] = g.uniform(.3, 1, m); h0 = g.uniform(0, .5)
    dc, de = g.normal(0, g.uniform(0, .5), m) * x, g.normal(0, g.uniform(0, .2), m); Q = np.linalg.qr(S)[0]; xp = x - Q @ (Q.T @ x); I = xp @ xp
    hh = np.clip(h0 + xp @ (h0 * dc + de) / I, 0, .5); n += 1; v += abs(hh - h0) > (h0 * np.sqrt(dc @ dc) + np.sqrt(de @ de)) / np.sqrt(I) + 1e-12
out.append(["adequacy bound, violations", n, v])
# (4) exact example
X1, X2, p, G = tree([15., 15., 10.]); B = [-price(-call(X2, K), G, p, .5, .8) for K in (105., 110., 115.)]
for K, b, f in zip((105, 110, 115), B, (Fraction(95, 24), Fraction(5, 2), Fraction(5, 12))): out.append([f"bid example K={K}, error against {f}", 1, abs(b - float(f))])
out.append(["bid example, butterfly", 1, B[0] - 2 * B[1] + B[2]]); v = a = arb = n = 0
for _ in range(150):
    X1, X2, p, G = tree(); al, lam = g.choice([.5, .75, .8]), g.choice([.12, .5]); Ks = np.arange(80., 121., 5.)
    c = np.array([price(call(X2, K), G, p, lam, al) for K in Ks]); b = np.array([-price(-call(X2, K), G, p, lam, al) for K in Ks]); n += 1
    v += (b[:-2] - 2 * b[1:-1] + b[2:]).min() < -1e-7; a += (c[:-2] - 2 * c[1:-1] + c[2:]).min() < -1e-7; arb += (c[:-2] + c[2:] - 2 * b[1:-1]).min() < -1e-7
out += [["bid curve not convex, trees", n, v], ["ask curve not convex, trees", n, a], ["butterfly arbitrage at ask and bid, trees", n, arb]]
# (5) book of four signed options
v = s = u = n = 0
for _ in range(200):
    X1, X2, p, G = tree(); al = g.uniform(.5, .97); H = np.array([g.choice([-1, 1]) * call(X2, K) for K in g.uniform(80, 120, 4)]); cap = lambda Y: price(Y, G, p, 1., al) - p @ Y
    Z = dual(H.sum(0), G, p, 1., al)[1]; k = np.array([(p * Z) @ y - p @ y for y in H]); alone = np.array([cap(y) for y in H]); n += 1
    s = max(s, abs(k.sum() - cap(H.sum(0)))); v += (k > alone + 1e-7).any(); u += cap(H.sum(0)) > alone.sum() + 1e-7
out += [["allocation: sum minus book capital, largest", n, s], ["allocation above stand-alone, books", n, v], ["book above sum of stand-alone, books", n, u]]
d = pd.DataFrame(out, columns=["check", "cases", "value"]); d.to_csv("results_new_results_checks.csv", index=False); print(d.to_string())
