"""C1 verdict: rule of projects/tail-capital-es-vs-variance-design.md, applied to h = 0.12.
Per option: median and IQR of dIV_fit over 10 seeds. Distinguishable if >= 10 of 40 options have
|median| > 0.10 vol pts with IQR < |median|. Outputs results_c1_by_option.csv, results_c1_verdict.csv."""
import glob
import pandas as pd

d = pd.concat([pd.read_csv(f) for f in glob.glob("results_c1_W*_0_9.csv")], ignore_index=True)
q = lambda s, p: s.quantile(p)
g = d.groupby(["world", "h", "var_form", "T", "K", "type"])
o = g.dIV_fit.agg(med="median", q25=lambda s: q(s, .25), q75=lambda s: q(s, .75), n="count").reset_index()
o["iqr"] = o.q75 - o.q25
o["med_atm"] = g.dIV_atm.median().values
o["cap_over_var"] = (g.cap.median() / g.var.median()).values
o["material"] = (o.med.abs() > 0.10) & (o.iqr < o.med.abs())
o.to_csv("results_c1_by_option.csv", index=False)
v = (o[o.h == 0.12].groupby(["world", "var_form"])
     .agg(n_options=("med", "size"), n_material=("material", "sum"), max_abs_med=("med", lambda s: s.abs().max()),
          median_abs_med=("med", lambda s: s.abs().median())).reset_index())
v["distinguishable"] = v.n_material >= 10
v.to_csv("results_c1_verdict.csv", index=False)
print(v.round(3).to_string())
print(o[o.h == 0.12].pivot_table(index=["world", "var_form", "T"], columns="K", values="med").round(2).to_string())
