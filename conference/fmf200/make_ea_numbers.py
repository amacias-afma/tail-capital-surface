"""Number macros for fmf200_extended_abstract.tex, from ../../sim result CSVs. Run from this folder."""
import pandas as pd
S = "../../sim/"
q = lambda s: (s.median(), s.quantile(.75) - s.quantile(.25))
V = {c: pd.read_csv(f"{S}results_c_{c}_0_9.csv") for c in ("V1", "V2", "V2b", "V2E")}
g = pd.read_csv(S + "results_g2_verdict.csv").set_index("hist_years")
c = pd.read_csv(S + "results_cC1_verdict.csv"); c = c[c.h == 0.12].set_index(["world", "var_form"])
b = pd.read_csv(S + "results_diag_b1_hmc.csv")
bm = b[b.world == "V2"].groupby(["estimator", "T", "K", "type"]).err_iv_pts.median().groupby("estimator").median()
L = []
mac = lambda n, v: L.append(r"\newcommand{\%s}{%s}" % (n, v))
for k, n in {"V1": "Vone", "V2": "Vtwo", "V2b": "Vtwob", "V2E": "VtwoE"}.items():
    h, hi = q(V[k].h_hat)
    mac(n + "h", "%.3f" % h); mac(n + "hi", "%.3f" % hi); mac(n + "s", "%.4f" % V[k].sigma_hat.median()); mac(n + "r", "%.2f" % V[k].iv_rmse_volpts.median())
mac("Vonecount", int((V["V1"].h_hat <= 0.01).sum())); mac("Arb", int(sum(V[k].arb_violations_fit.sum() for k in V)))
for y, n in ((10, "Gten"), (30, "Gthirty")):
    mac(n + "inf", int(g.loc[y, "informative"])); mac(n + "cov", int(g.loc[y, "coverage"])); mac(n + "fp", int(g.loc[y, "false_pos"])); mac(n + "w", "%.2f" % g.loc[y, "med_width"])
mac("Gtenpoint", "%.2f" % g.loc[10, "med_h_point_cap"])
for w, n in (("W1", "M"), ("W2", "G")):
    for f, fn in (("Tvar", "var"), ("Tsd", "sd")):
        mac("C" + n + fn + "n", int(c.loc[(w, f), "n"])); mac("C" + n + fn + "d", "%.2f" % c.loc[(w, f), "d"])
mac("Bins", "%.3f" % abs(bm["insample"])); mac("Bcf", "%.3f" % abs(bm["crossfit"]))
open("ea_numbers.tex", "w").write("\n".join(L) + "\n")
