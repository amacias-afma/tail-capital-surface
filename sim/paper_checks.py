"""Figures quoted in the text that come from closed forms or from stored results, not from new simulations -> results_paper_checks.csv.
(a) Remark 1: maturity below which a static long position has negative rho_lambda under Black-Scholes. (b) Capital under two correction rules.
(c) Adequacy bound for V2E and the tolerance it implies in V2. Computed after the experiments; exploratory."""
import glob
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.stats import norm
import tc_run_c as t

out = {}
prem, vol, h, al = .06, .20, .12, .975
rho = lambda T: (1 - h * T) * (1 - np.exp(prem * T)) + h * T * (1 - np.exp(prem * T) * norm.cdf(norm.ppf(1 - al) - vol * np.sqrt(T)) / (1 - al))
out["static_long_threshold_years"] = brentq(rho, .3, 5)
a, b = pd.read_csv("results_c_market_V2.csv"), pd.read_csv("results_c_market_V2E.csv"); r = b.cap_true / a.cap_true - 1
out.update(cap_rule_med_pct=100 * r.median(), cap_rule_min_pct=100 * r.min(), cap_rule_max_pct=100 * r.max())
v = pd.read_csv("results_d_verdict.csv").set_index(["case", "reading"])
out["cap_no_jumps_ratio"] = np.sqrt(v.info_h["V2b", "by_maturity"] / v.info_h["V2", "by_maturity"])
w = 1 / np.array([t.cg.bs_vega(K, T, s) for (T, K, c), s in zip(t.GRID, t.iv(b.mkt.values))]) ** 2; x = t.TVEC * a.cap_true.values
eps = np.sqrt((w * (b.EH - a.EH) ** 2).mean()); eta = np.sqrt((w * (t.TVEC * (b.cap_true - a.cap_true)) ** 2).sum() / (w * x * x).sum()); out.update(eps_V2E_volpts=100 * eps, eta_V2E=eta)
for k in ("single", "by_maturity"):
    q = v.loc[("V2E", k)]; out[f"bound_V2E_{k}"] = (.12 * eta * np.sqrt(q.info_h) + eps * np.sqrt(40)) / np.sqrt(q.useful_info); out[f"error_V2E_{k}"] = q.h_abs_err
    out[f"tolerance_V2_{k}_volpts"] = 100 * .02 * np.sqrt(v.useful_info["V2", k] / 40)
g = pd.concat([pd.read_csv(f).assign(y=int(f[-6:-4])) for f in glob.glob("results_g2_seed*_y*.csv") if "oracle" not in f] + [pd.read_csv(f)[lambda d: d.kind != "oracle"].assign(y=10) for f in glob.glob("results_g2_seed*_oracle_y10.csv")])
g = g[(g.market == "cap")]
for y in (10, 30):
    d = g[(g.y == y)]; out[f"g2_draws_{y}y"] = (d.b >= 0).sum(); out[f"g2_draws_above_bound_{y}y"] = ((d.b >= 0) & (d.h_hat > .5)).sum()
S = pd.read_csv("results_g2_sets.csv", keep_default_na=False); p = S[S.market == "cap"].h_point.astype(float); out.update(g2_points=len(p), g2_points_above=(p > .12).sum())
pd.Series(out, name="value").rename_axis("quantity").to_csv("results_paper_checks.csv"); print(pd.Series(out).round(4).to_string())
