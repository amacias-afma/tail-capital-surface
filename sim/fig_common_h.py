"""Figure and exploratory misfit check (not a pre-registered rule) for common_h_test.py. Reads the CSV only."""
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, pandas as pd
from scipy.stats import chi2
d = pd.read_csv("results_common_h_fit.csv"); d = d[(d.seed >= 20) & (d.who == "pool")]
p = d.assign(p=[chi2.sf(2 * c, 120 - (16 if r == "PF" else 22)) for c, r in zip(d.cost, d.reading)])
t = p.groupby(["scenario", "reading"]).p.agg(n_reject_5pct=lambda v: int((v < .05).sum()), p_med="median").reset_index(); t.to_csv("results_common_h_misfit.csv", index=False); print(t.to_string())
print(d.pivot(index=["scenario", "seed"], columns="reading", values="h").loc["S5"].round(3).T.to_string())
lab = {"S1": "S1  P correct", "S2": "S2  larger charge in A2", "S3": "S3  jump premium in A1", "S4": "S4  jump premium in all", "S5": "S5  jumps outside the family", "S6": "S6  jump premium, no charge"}
f, ax = plt.subplots(figsize=(8.2, 4.6)); ink, mut = "#1a1a19", "#6b6a64"
for n, s in enumerate(lab):
    y = -n
    t0 = 0 if s == "S6" else .12; ax.plot([t0, t0], [y - .36, y + .36], color=ink, lw=1.6, zorder=1, label="True charge" if n == 0 else None)
    for r, c, o, l in (("PF", "#2a78d6", .16, "Jumps of P fixed"), ("PL", "#1baf7a", -.16, "Jumps of P fitted")):
        h = d[(d.scenario == s) & (d.reading == r)].h; q = h.quantile([.25, .5, .75]).values
        ax.plot(h, [y + o] * len(h), "o", ms=4, color=c, alpha=.28, mew=0, zorder=2); ax.plot([q[0], q[2]], [y + o] * 2, color=c, lw=3.5, solid_capstyle="round", zorder=3)
        ax.plot(q[1], y + o, "o" if r == "PF" else "D", ms=8, color=c, mec="white", mew=1.4, zorder=4, label=l if n == 0 else None)
ax.set_yticks([-n for n in range(6)], list(lab.values()), color=ink); ax.set_xlabel("Pooled estimate of h (three underlyings, 20 evaluation seeds)", color=ink)
ax.tick_params(length=0, colors=mut); plt.setp(ax.get_yticklabels(), color=ink); ax.grid(axis="x", color="#e6e5df", lw=.8); ax.set_axisbelow(True); [v.set_visible(False) for v in ax.spines.values()]
ax.legend(loc="upper center", bbox_to_anchor=(.4, 1.12), ncol=3, frameon=False, labelcolor=ink); ax.text(1, -.17, "In S2 the true charge is 0.24 in A2 and 0.12 in A1 and A3.", transform=ax.transAxes, ha="right", fontsize=8, color=mut)
f.tight_layout(); f.savefig("fig_common_h.png", dpi=180); f.savefig("../paper/figures/fig_common_h.pdf")
