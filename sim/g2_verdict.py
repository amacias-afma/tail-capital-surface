"""G2 verdict, applying the rules of projects/tail-capital-g2-p-uncertainty-design.md exactly.
Written 2026-12-16 before aggregating results. Set per seed = [q5, q95] of the B = 10 draw values
(numpy linear-interpolation quantiles). Output: results_g2_sets.csv and results_g2_verdict.csv."""
import glob
import numpy as np
import pandas as pd

d = pd.concat([pd.read_csv(f, keep_default_na=False) for f in sorted(glob.glob("results_g2_seed*_*.csv"))], ignore_index=True)
rows = []
for (L, mkt, s), g in d[d.kind != "oracle"].groupby(["hist_years", "market", "seed"]):
    dr = g[g.kind == "draw"].h_hat.values
    assert len(dr) == 10, (L, mkt, s, len(dr))
    orc = d[(d.kind == "oracle") & (d.seed == s) & (d.market == mkt)].h_hat
    rows.append(dict(hist_years=L, market=mkt, seed=s, h_point=g[g.kind == "point"].h_hat.iloc[0],
                     q5=np.quantile(dr, .05), q95=np.quantile(dr, .95), h_oracle=orc.iloc[0] if len(orc) else np.nan,
                     n_at_bound=int(g.at_bound.sum()), med_rmse=g.iv_rmse_volpts.median()))
S = pd.DataFrame(rows); S["width"] = S.q95 - S.q5
S.to_csv("results_g2_sets.csv", index=False)
V = []
for L in sorted(S.hist_years.unique()):
    c = S[(S.hist_years == L) & (S.market == "cap")]; n = S[(S.hist_years == L) & (S.market == "null")]
    inf = int(((c.q5 > 0) & (c.width < 0.10)).sum()); cov = int(((c.q5 <= 0.12) & (c.q95 >= 0.12)).sum())
    fp = int((n.q5 > 0).sum())
    V.append(dict(hist_years=L, n_seeds_cap=len(c), n_seeds_null=len(n), informative=inf, coverage=cov,
                  false_pos=fp, pass_informative=inf >= 4, pass_coverage=cov >= 4, pass_null=fp <= 1,
                  med_width=c.width.median(), med_h_point_cap=c.h_point.median(), med_h_point_null=n.h_point.median()))
V = pd.DataFrame(V); V.to_csv("results_g2_verdict.csv", index=False)
print(S.round(4).to_string()); print(V.round(4).to_string())
