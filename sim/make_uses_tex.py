"""Builds tex/uses_section.tex from results_uses_*.csv (no hand-typed numbers)."""
import glob
import pandas as pd
H, HOWN = 0.12, 0.08
h = pd.concat([pd.read_csv(f) for f in glob.glob("results_uses_hedgevalue_*.csv")])
i = pd.concat([pd.read_csv(f) for f in glob.glob("results_uses_impliedh_*.csv")])
nseeds = h.seed.nunique()
cap = h.groupby(["T", "K", "type", "hedge_set"]).cap.median().unstack("hedge_set").reset_index()
eh = h.groupby(["T", "K", "type"]).EH.first().reset_index()
share = {v: (cap[v] / cap["A"]).median() for v in "BCDE"}
c1 = cap[cap["T"] == 1.0].merge(eh)
rows3 = "\n".join(rf"{int(r.K)} {r.type} & {r.EH:.2f} & {r.A:.2f} & {r.B:.2f} & {r.C:.2f} & {r.D:.2f} & {r.E:.2f} & {H*r.A:.2f} & {H*r.D:.2f} & {H*r.E:.2f} \\" for r in c1.itertuples())
ex = c1[(c1.K == 95)].iloc[0]
g = i.groupby(["market", "T", "K", "type"]).agg(h=("h_K", "median"), iqr=("h_K", lambda s: s.quantile(.75) - s.quantile(.25)), cap=("cap_desk", "median")).reset_index()
def tab(T):
    a = g[(g["T"] == T) & (g.market == "M1")].set_index("K"); b = g[(g["T"] == T) & (g.market == "M2")].set_index("K")
    return "\n".join(rf"{K:g} {a.loc[K,'type']} & {a.loc[K,'h']:.3f} & {b.loc[K,'h']:.3f} & {(b.loc[K,'h']-HOWN)*T*b.loc[K,'cap']:.2f} \\" for K in a.index)
m1 = g[g.market == "M1"].h; m2p = g[(g.market == "M2") & (g.type == "put")].h; m2c = g[(g.market == "M2") & (g.type == "call")].h
iqrmax = g.iqr.median()
tex = rf"""\section{{What the reading is for}}\label{{sec:uses}}
The implied charge is conditional on the reference measure of the user, as an implied volatility is conditional on Black--Scholes. It is useful for the same reason: it restates prices in a unit the user already manages, here a cost of capital per year on the Expected Shortfall of the risk the hedge leaves. Five uses follow; (b) and (c) are illustrated on synthetic data (Merton reference measure of Section~\ref{{sec:validation}}, {nseeds} seeds, medians; \texttt{{uses\_demo.py}}). The illustrations are descriptive: no hypothesis is tested.

\paragraph{{(a) Pricing what is not quoted.}} Given a charge $h$ (calibrated on liquid vanillas, or the user's own cost of capital), any claim $H$ with maturity $T$ is priced as $\E^P[H]+hT\,\Capl^*(H)$, with the bid obtained from $-H$. This forward use needs no inversion and is not affected by the identification limits of Section~\ref{{sec:validation}}.

\paragraph{{(b) What a hedge is worth.}} $\Capl^*_K$ depends on the hedge set, and $hT$ times its reduction is the value of having that set. Table~\ref{{tab:hedge}} reports the one-year options under five sets: A no hedge; B a static position in the underlying; C the delta family rebalanced monthly; D the same family rebalanced every step; E the set D plus static positions in two options of the same maturity (the 85 put and the 125 call), entered at fair value, which ignores their own charge and is therefore an upper bound on their value. Over the 40 options of the grid the median capital left, as a share of the unhedged capital, is {100*share['B']:.0f}\% (B), {100*share['C']:.0f}\% (C), {100*share['D']:.0f}\% (D) and {100*share['E']:.0f}\% (E). For the one-year 95 put, with fair value {ex.EH:.2f}, the charge at $h=0.12$ falls from {H*ex.A:.2f} unhedged to {H*ex.D:.2f} with dynamic hedging and to {H*ex.E:.2f} when the two options are added: at this $h$ access to the two options is worth {H*(ex.D-ex.E):.2f} per unit of that put. The capital is zero for the two instruments themselves, as Proposition~\ref{{prop:bounds}}(iii) requires.

\begin{{table}}[h]\centering\small
\caption{{Irreducible tail capital of the one-year options by hedge set (medians over {nseeds} seeds), and charge $hT\,\Capl^*$ at $h=0.12$.}}\label{{tab:hedge}}
\begin{{tabular}}{{lccccccccc}}
\toprule
 & fair & \multicolumn{{5}}{{c}}{{$\Capl^*$ by hedge set}} & \multicolumn{{3}}{{c}}{{charge at $h=0.12$}}\\
Option & value & A & B & C & D & E & A & D & E\\
\midrule
{rows3}
\bottomrule
\end{{tabular}}
\end{{table}}

\paragraph{{(c) Sell or not: the return the market pays on tail capital.}} With its own reference measure and hedge set, a desk reads each quote as a return per year on the capital the option consumes, $h_K=(C^{{\rm mkt}}_K-\E^P[H_K])/(T\,\Capl^*_K)$, and compares it with its own cost of capital. Table~\ref{{tab:sell}} shows two synthetic markets read by the same desk (reference measure and hedge set D as above). In M1 quotes carry a pure charge of $0.12$: the desk reads $h_K$ between {m1.min():.3f} and {m1.max():.3f} on all 40 options, flat across strikes. In M2 the market also prices a crash premium (the jump law is the Esscher-corrected one) that the desk's measure does not contain: the desk reads {m2p.min():.2f}--{m2p.max():.2f} on puts and {m2c.min():.2f}--{m2c.max():.2f} on calls, highest on short-dated puts near the money. With an own cost of capital of $0.08$, the last column is the expected margin per option sold and hedged, $(h_K-0.08)\,T\,\Capl^*_K$. The spread of $h_K$ across seeds is small (median IQR {iqrmax:.3f}).

\begin{{table}}[h]\centering\small
\caption{{Return on tail capital read by the desk, $h_K$ (medians over {nseeds} seeds), and margin over an own cost of capital of $0.08$ in market M2.}}\label{{tab:sell}}
\begin{{tabular}}{{lccc@{{\qquad}}lccc}}
\toprule
\multicolumn{{4}}{{c}}{{3 months}} & \multicolumn{{4}}{{c}}{{1 year}}\\
Option & M1 & M2 & margin & Option & M1 & M2 & margin\\
\midrule
"""
ta, tb = tab(0.25).split("\n"), tab(1.0).split("\n")
tex += "\n".join(x.rstrip("\\ ") + " & " + y for x, y in zip(ta, tb))
tex += rf"""
\bottomrule
\end{{tabular}}
\end{{table}}

The reading is a statement under the desk's measure. A flat $h_K$ above the own cost of capital says that selling and hedging pays for the capital it uses. A pattern in $h_K$, as in M2, says that the market pays more per unit of the desk's capital on some options, either because they are rich or because the desk's measure understates their risk; the number locates the disagreement, and does not say which side is right (Section~\ref{{sec:implied}}).

\paragraph{{(d) A check of the user's risk model.}} An implausible charge together with a poor fit (V2b) signals that the reference measure lacks a risk the market prices. Read this way the calibration is an inexpensive test of the desk's model against the surface.

\paragraph{{(e) Monitoring.}} With the reference measure held fixed, changes of $\hat h$ over time would track the price of unhedgeable tail risk. Whether errors in the measure cancel in such changes is a conjecture, not yet tested.
"""
open("../paper/uses_section.tex", "w").write(tex)
