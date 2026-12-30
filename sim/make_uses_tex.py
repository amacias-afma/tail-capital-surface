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
PC = pd.read_csv("results_paper_checks.csv", index_col=0).value; D = pd.read_csv("results_d_verdict.csv").set_index(["case", "reading"])
CX = pd.read_csv("results_common_h_extension.csv").set_index("method").err_med
B = pd.concat([pd.read_csv(f) for f in sorted(glob.glob("results_kva_books_*.csv"))]).groupby("book").median(numeric_only=True)
TR = pd.concat([pd.read_csv(f) for f in sorted(glob.glob("results_kva_trade_*.csv"))]).groupby(["book", "side"]).median(numeric_only=True)
AL = pd.concat([pd.read_csv(f) for f in sorted(glob.glob("results_kva_alloc_*.csv"))]); above = int((AL.contribution > AL.alone_fit + 1e-6).sum())
brow = lambda b, lab: rf"{lab} & {B.sum_alone[b]:.1f} & {B.book_cap[b]:.1f} & {100*B.reduction[b]:.0f}\% & {B.kva_sum[b]:.2f} & {B.kva_book[b]:.2f} & {TR.incremental[b, 'sell']:.2f} & {TR.alone[b, 'sell']:.2f} \\"
ret = lambda b: H * TR.alone[b, 'sell'] / TR.incremental[b, 'sell']
q1 = g[(g.market == "M1") & (g["T"] == 1.0) & (g.K == 95)].iloc[0]; kq = q1.h * q1.cap; ko = HOWN * q1.cap
q2 = g[(g.market == "M2") & (g["T"] == 1.0) & (g.K == 95)].iloc[0]; kq2 = q2.h * q2.cap
tex = rf"""\section{{What the reading is for}}\label{{sec:uses}}
The implied charge is conditional on the reference measure of the user, as an implied volatility is conditional on Black--Scholes. It is useful for the same reason: it restates prices in a unit the user already manages, here a premium per year on the Expected Shortfall of the risk the hedge leaves, which the user can compare with a cost of capital. Depending on a measure is not a defect in itself; what is required is to declare it and to say which uses are sensitive to it. Table~\ref{{tab:sens}} does so. Seven uses follow, and none is validated on market data. (a) is an implication of the pricing rule, with one synthetic illustration. (b), (c) and (f) are synthetic illustrations (Merton reference measure of Section~\ref{{sec:validation}}, {nseeds} seeds, medians); they are descriptive, and no hypothesis is tested. (d) is a synthetic illustration and works in one direction only. (e) is a conjecture, not tested. (g) is an identity under ask quotes, not tested.

\begin{{table}}[h]\centering\small
\caption{{Sensitivity of the uses to the reference measure, as seen in this paper.}}\label{{tab:sens}}
\begin{{tabular}}{{p{{4.6cm}}p{{3.2cm}}p{{6.6cm}}}}
\toprule
Use & Depends on & Effect of a wrong measure\\
\midrule
From a quote to $h_K$ and back, under the same $P$ & nothing else & none, up to the numerical error of the fair value and the capital; requires $\Capl^*_K>0$ and a quote above the fair value\\
Value of a hedge (b), capital of a book (f) & capital & correction rule: $+{PC.cap_rule_med_pct:.0f}\%$ in the median ({PC.cap_rule_min_pct:.0f}\% to {PC.cap_rule_max_pct:.0f}\%); omitting the jumps: capital falls to about {100*PC.cap_no_jumps_ratio:.0f}\%\\
Level of $\hat h$, sell or not (c), charging once (f) & fair value and capital & correction rule: $\hat h$ from $0.12$ to {D.h_med['V2E','by_maturity']:.2f}\\
\bottomrule
\end{{tabular}}
\end{{table}}

\paragraph{{(a) Pricing what is not quoted.}} Given a charge $h$ (calibrated on liquid options, or the user's own cost of capital), any claim $H$ with maturity $T$ is priced as $\E^P[H]+hT\,\Capl^*(H)$, and the bid is $\E^P[H]-hT\,\Capl^*(-H)$, for $hT\le1$ (Section~\ref{{sec:setting}}). This forward use needs no inversion, but the fair value still carries the error of the reference measure and of its correction rule (Section~\ref{{sec:validation}}). The charge can be estimated on liquid underlyings and carried to one with few quotes, which then only have to fix its volatilities. What is carried over is $h$, the price of capital; the tails that require the capital come from the reference measure of the illiquid underlying. In the test of Section~\ref{{sec:common}} this priced its unquoted options with a median error of {CX.h_common:.2f} vol points, against {CX.no_charge:.2f} without a charge. The resulting value contains no illiquidity premium.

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

\paragraph{{(c) Sell or not: the return the market pays on tail capital.}} With its own reference measure and hedge set, a desk reads each quote as a return per year on the capital the option consumes, $h_K=(C^{{\rm mkt}}_K-\E^P[H_K])/(T\,\Capl^*_K)$, and compares it with its own cost of capital. This is an ex-ante return on risk capital, computed with the capital of the option alone; a desk with a book uses the increment of Remark~\ref{{rem:desk}}. Table~\ref{{tab:sell}} shows two synthetic markets read by the same desk (reference measure and hedge set D as above). In M1 quotes carry a pure charge of $0.12$: the desk reads $h_K$ between {m1.min():.3f} and {m1.max():.3f} on all 40 options, flat across strikes. In M2 the market also prices a crash premium (the jump law is the Esscher-corrected one) that the desk's measure does not contain: the desk reads {m2p.min():.2f}--{m2p.max():.2f} on puts and {m2c.min():.2f}--{m2c.max():.2f} on calls, highest on short-dated puts near the money. With an own cost of capital of $0.08$, the last column is the expected margin per option sold and hedged, $(h_K-0.08)\,T\,\Capl^*_K$. The spread of $h_K$ across seeds is small (median IQR {iqrmax:.3f}).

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

The reading is a statement under the desk's measure. A flat $h_K$ above the own cost of capital says that, if that measure is right, selling and hedging pays for the capital it uses. A pattern in $h_K$, as in M2, says that the market pays more per unit of the desk's capital on some options, either because they are rich or because the desk's measure understates their risk; the number locates the disagreement, and does not say which side is right (Section~\ref{{sec:implied}}).

\paragraph{{(d) A check of the reference measure.}} A poor fit signals that the reference measure lacks a risk the market prices. The warning is the misfit, not the level of the charge: without the jumps (V2b) the misfit is {D.iv_rmse['V2b','by_maturity']:.1f} vol points while the charge looks plausible. The check is one-sided: V2E shows that an error in the correction rule can more than double the charge with a misfit of {D.iv_rmse['V2E','by_maturity']:.1f} vol points.

\paragraph{{(e) Monitoring.}} With the reference measure held fixed, changes of $\hat h$ over time would track the price of unhedgeable tail risk. Whether errors in the measure cancel in such changes is a conjecture, not yet tested.

\subsection*{{(f) Capital valuation adjustment for a book}}
\emph{{Charging the residual once.}} A desk that values a claim off a surface calibrated to market quotes and then adds its own capital valuation adjustment (KVA) may charge the same tail risk twice, because the quotes already pay for the risk the hedge leaves. In our terms the ask quote is $C^{{\rm mkt}}_K=\E^P[H_K]+\hat h_KT\,\Capl^*_K$. Adding $h_{{\rm own}}T\,\Capl^*_K$ to it overstates the desk's own price, $\E^P[H_K]+h_{{\rm own}}T\,\Capl^*_K$, by exactly $\hat h_KT\,\Capl^*_K=C^{{\rm mkt}}_K-\E^P[H_K]$. The consistent adjustment on top of the quote is $(h_{{\rm own}}-\hat h_K)T\,\Capl^*_K$, which is negative when the market already pays more than the desk requires. For the one-year 95 put in market M1 the fair value is {ex.EH:.2f} and the quote {ex.EH+kq:.2f}. With an own cost of capital of $0.08$ the desk's price is {ex.EH+ko:.2f}; adding its charge to the quote gives {ex.EH+kq+ko:.2f}, {100*(kq/(ex.EH+ko)):.0f}\% too much. The subtraction is valid only if the desk trusts its $P$: if the excess of the quote pays for a risk that $P$ does not contain, discounting it understates the price. In market M2 the quote of the same put is {ex.EH+kq2:.2f}, because it carries a crash premium absent from the desk's measure; the rule still returns {ex.EH+ko:.2f} and removes that premium together with the charge. For a surface calibrated to mid quotes the overlap is smaller: with the bid of Remark~\ref{{rem:spread}} it is $hT[\Capl^*(H)-\Capl^*(-H)]/2$. This matters for products valued off a calibrated surface; for a quoted option the price is the market's and the question is use (c).

\emph{{The capital of a book.}} For positions $H_1,\dots,H_n$ of common maturity $T$ (sold positions with sign $+$, bought with sign $-$), the adjustment is $\mathrm{{KVA}}=h_{{\rm own}}T\,\Capl^*(H_1+\dots+H_n)$, computed with one hedge for the whole book. A new trade $H$ is charged its increment, $h_{{\rm own}}T\,[\Capl^*(B+H)-\Capl^*(B)]$ for a book $B$, which can be negative.

\begin{{proposition}}[Book capital and its allocation]\label{{prop:book}}
\leavevmode\footnote{{Checked numerically on random instances (\texttt{{sim/check\_new\_results.py}}); not yet reviewed independently.}}
Let $\Omega$ be finite, $\Phi$ linear and $\E^P[G(\varphi)]=0$ for every $\varphi\in\Phi$. Then (i) $\Capl^*(\sum_iH_i)\le\sum_i\Capl^*(H_i)$, and the increment of a trade $H$ is at most $\Capl^*(H)$. (ii) Let $Q^*$ attain the maximum in Proposition~\ref{{prop:dual}} with $\lambda=1$ for the book. The contributions $k_i=\E^{{Q^*}}[H_i]-\E^P[H_i]$ add up to the capital of the book, and $k_i\le\Capl^*(H_i)$ for every $i$.
\end{{proposition}}
\begin{{proof}}
(i) $\ES-\E^P$ is subadditive and the sum of two hedges in $\Phi$ is in $\Phi$; take infima. (ii) By Propositions~\ref{{prop:decomp}} and~\ref{{prop:dual}} with $\lambda=1$, $\Capl^*(H)=\max_{{Q\in\mathcal Q_1}}\E^Q[H]-\E^P[H]$. Linearity in $H$ gives the sum; $Q^*$ is feasible for each $H_i$ but need not be its maximiser, which gives the bound.
\end{{proof}}

The allocation is the Euler, or risk-envelope, principle, which we do not claim as new; if $Q^*$ is not unique, neither is the allocation. Table~\ref{{tab:book}} illustrates it with the eight one-year options in three books. Netting reduces the capital by {100*B.reduction.min():.0f}\% to {100*B.reduction.max():.0f}\%, and the more the positions offset each other the larger the reduction. Selling one more 95 put costs {TR.incremental['L1_all_sold','sell']:.2f} of capital in the book of sold options and {TR.incremental['L3_puts_sold_calls_bought','sell']:.2f} in the book of sold puts and bought calls, against {TR.alone['L1_all_sold','sell']:.2f} alone. By Remark~\ref{{rem:desk}}, a quote with an implied charge of ${H:.2f}$ then pays {ret('L1_all_sold'):.2f} and {ret('L3_puts_sold_calls_bought'):.2f} per year on the capital each desk adds. In the sample, {['none', str(above)][int(above > 0)]} of the {len(AL)} contributions exceeds the capital of its position alone.

\begin{{table}}[h]\centering\small
\caption{{Capital and capital valuation adjustment of three books of eight one-year options (medians over {nseeds} seeds, own cost of capital $0.08$). The last two columns are the capital of selling one more 95 put, in the book and alone.}}\label{{tab:book}}
\begin{{tabular}}{{lccccccc}}
\toprule
 & \multicolumn{{3}}{{c}}{{capital}} & \multicolumn{{2}}{{c}}{{KVA}} & \multicolumn{{2}}{{c}}{{one more 95 put}}\\
Book & sum & book & reduction & sum & book & in the book & alone\\
\midrule
{brow('L1_all_sold','All sold')}
{brow('L2_spreads','Spreads')}
{brow('L3_puts_sold_calls_bought','Puts sold, calls bought')}
\bottomrule
\end{{tabular}}
\end{{table}}

\emph{{Limits.}} $\Capl^*$ is the ES of the residual to maturity, not regulatory capital, which has its own rules and horizons, and it is held constant over $[0,T]$, while the usual KVA integrates a profile of capital over time [Green--Kenyon--Dennis 2014, equation~(32)]. There the cost of capital is an internal input of the bank (their Section~3.1); here it is compared with the one the quotes imply. The overlap concerns only the capital for the market risk of the hedging residual; capital for counterparty credit risk, and the credit, funding and margin adjustments, are outside this paper. The books have one underlying and one maturity.

\subsection*{{(g) Implied against realised volatility}}
The gap between implied and realised variance is usually read as a premium for variance risk. Carr and Wu (2009) measure it with a portfolio of out-of-the-money options weighted by $1/K^2$, at mid quotes; Bakshi and Kapadia (2003) with the gains of delta-hedged options, whose mean is zero up to discretisation error when volatility risk is not priced (their Proposition~1). In our price the buyer who pays the ask and hedges loses $hT\,\Capl^*_K$ on average even if volatility carries no premium: the loss pays for the capital of the seller. A desk that sells volatility should therefore compare the gap with the capital the position uses, and only $(\hat h_K-h_{{\rm own}})T\,\Capl^*_K$ is margin.

The same holds for an index of the VIX type, $I^2=\frac{{2e^{{rT}}}}{{T}}\int C^{{\rm otm}}(K)\,K^{{-2}}\,dK$ over out-of-the-money options with the forward held fixed. Since the price is affine in $h$, an index built from ask quotes satisfies
\[I^2=I^2_{{\rm fair}}+2h\,e^{{rT}}\int\frac{{\Capl^*_K}}{{K^2}}\,dK:\]
the maturity cancels, and a dearer charge raises the index with no change in the reference measure. Here $I^2_{{\rm fair}}$ is the index at fair values; with jumps it differs from the expected quadratic variation, and the formula ignores the discrete and truncated strike grid of an actual index. With mid quotes and the bid of Remark~\ref{{rem:spread}}, the second term becomes $h\,e^{{rT}}\int[\Capl^*(H_K)-\Capl^*(-H_K)]\,K^{{-2}}\,dK$: only half the difference between the capital of the seller and that of the buyer enters.

This does not show that the variance premium is capital. Carr and Wu (2009, Table~8) find that for the S\&P and Dow indexes it stays significantly negative when bid quotes are used. A dealer with an empty book bids below fair value (Remark~\ref{{rem:spread}}), so our charge alone cannot produce that. It requires a premium the measure does not contain, or a dealer who is already short and for whom buying releases capital; G\^arleanu, Pedersen and Poteshman (2009) document that dealers are net short index options. Quotes alone do not separate the two.
"""
open("../paper/uses_section.tex", "w").write(tex)
open("../paper/uses_macros.tex", "w").write("\n".join([rf"\newcommand{{\SpreadCharge}}{{{H*ex.D:.2f}}}", rf"\newcommand{{\SpreadFair}}{{{ex.EH:.2f}}}", rf"\newcommand{{\SpreadPct}}{{{100*H*ex.D/ex.EH:.0f}}}", rf"\newcommand{{\MismatchH}}{{{H*ex.E/ex.D:.3f}}}"]) + "\n")
