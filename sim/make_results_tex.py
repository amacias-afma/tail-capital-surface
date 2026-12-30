"""Builds tex/results_validation.tex for the consolidated draft from result CSVs only (no hand-typed numbers).
Sources: results_c_*.csv, results_cC1_W*.csv (tc_run_c.py); results_diag_b*.csv; results_g1_gjr_fhs_*.csv;
results_g2_sets.csv, results_g2_verdict.csv, results_g2_market_seed*.csv (g2_verdict.py must have been run);
results_d_*.csv (tc_run_d.py); results_term_verdict.csv; results_objective_minima*.csv; results_common_h_*.csv (common_h_test.py);
results_stage0_*.csv (stage0_test.py); results_paper_checks.csv (paper_checks.py). Tokens <<...>> in the templates are Python expressions."""
import re
import glob
import numpy as np
import pandas as pd

iqr = lambda s: s.quantile(.75) - s.quantile(.25)
render = lambda t: re.sub(r"<<(.+?)>>", lambda k: str(eval(k.group(1))), t, flags=re.S)
D = pd.read_csv("results_d_verdict.csv").set_index(["case", "reading"]); DF = pd.read_csv("results_d_fit.csv").set_index(["case", "reading"]).sort_index()
BM, SG = "by_maturity", "single"
hq = lambda c, r: f"{D.h_med[c, r]:.3f} ({D.h_iqr[c, r]:.3f})"
verr = D.loc[('V2', BM), 'err_s_1M':'err_s_2Y'].max(); nfail = int((D.loc[('V2', BM), 'err_s_1M':'err_s_2Y'] > .10 - 1e-9).sum())
sr = lambda c: f"{D.loc[(c, BM), 's_1M':'s_2Y'].min():.3f}--{D.loc[(c, BM), 's_1M':'s_2Y'].max():.3f}"
drow = lambda c, lab, h0: rf"{lab} & {h0} & {hq(c, BM)} & {sr(c)} & {D.useful_info[c, BM]:.2f} & {D.iv_rmse[c, BM]:.2f} & {hq(c, SG)} & {D.iv_rmse[c, SG]:.2f} & {dict(V1='met' if D.met['V1', BM] in (True, 'True') else 'NOT met', V2=r'$\hat h$ only$^\dagger$' if D.met['V2', BM] in (True, 'True') else 'NOT met').get(c, '--')} \\"
TV = pd.read_csv("results_term_verdict.csv").set_index(["market", "reading"]); OM = pd.read_csv("results_objective_minima.csv").set_index("case"); PC = pd.read_csv("results_paper_checks.csv", index_col=0).value
CS = pd.read_csv("results_common_h_summary.csv").set_index(["scenario", "reading", "who"]); CQ = pd.read_csv("results_common_h_Q.csv").set_index(["reading", "scenario"]).n_reject_of_20
CX = pd.read_csv("results_common_h_extension.csv").set_index("method"); CJ = pd.read_csv("results_common_h_jumps.csv").assign(g=lambda d: 100 * (1 - d.iqr_common / d.iqr_own)); CM = pd.read_csv("results_common_h_misfit.csv").set_index(["scenario", "reading"]).n_reject_5pct
CF = pd.read_csv("results_common_h_fit.csv"); CF = CF[(CF.seed >= 20) & (CF.who == "pool") & (CF.scenario == "S5")].pivot(index="seed", columns="reading", values="h")
cp = lambda sc, r, w="pool": f"{CS.h_med[sc, r, w]:.3f} ({CS.iqr[sc, r, w]:.3f})"
Z = pd.read_csv("results_stage0_summary.csv").set_index("case"); ZC = pd.read_csv("results_stage0_calibration.csv", index_col=0).value; ZF = pd.read_csv("results_stage0_fit.csv")
z4 = ZF[(ZF.case == "E4") & (ZF.seed >= 120)]; n4 = int((z4.h_PF - 1.645 * ZC.sd_PF > 0).sum())
INF = r'$\infty$'
zrow = lambda c, lab: rf"{c} & {lab} & {Z.h_true[c]:.2f} & {INF if np.isinf(Z.h_det_med[c]) else format(Z.h_det_med[c], '.3f')} & {'--' if c == 'E8' else format(Z.PF_med[c], '.3f')} & {'--' if c == 'E8' else format(Z.PL_med[c], '.3f')} & {int(Z.n_charge[c])}/20 & {int(Z.n_warning[c])}/20 \\"
assert int(Z.n_not_evaluable["E8"]) == 20 and int(Z.n_no_material.sum()) == 0

# diagnostics
b1 = pd.read_csv("results_diag_b1_hmc.csv")
b1m = b1.groupby(["world", "estimator", "T", "K", "type"]).err_iv_pts.median().groupby(["world", "estimator"]).median()
b2 = pd.read_csv("results_diag_b2_spline.csv").groupby(["sigma_factor", "T", "K", "type"]).dIV_pts_spline_minus_exact.median().abs()
b3 = pd.read_csv("results_diag_b3_martingale_rule.csv"); ep = pd.read_csv("results_diag_b3_esscher_params.csv").iloc[0]
b3m = b3.groupby(["rule", "T", "K", "type"])[["iv_EH_pts", "iv_charge_pts"]].median().reset_index()
A = b3m[b3m.rule == "a_drift"].set_index(["T", "K", "type"]); B = b3m[b3m.rule == "b_esscher"].set_index(["T", "K", "type"])
dEH = (B.iv_EH_pts - A.iv_EH_pts).abs(); dCh = (B.iv_charge_pts - A.iv_charge_pts).abs()

# G1, G2
g1 = pd.concat([pd.read_csv("results_g1_gjr_fhs_a.csv"), pd.read_csv("results_g1_gjr_fhs_b.csv")])
S = pd.read_csv("results_g2_sets.csv", keep_default_na=False); G = pd.read_csv("results_g2_verdict.csv").set_index("hist_years")
sig = pd.concat([pd.read_csv(f) for f in glob.glob("results_g2_market_seed*.csv")]).signal_volpts.median()
ncal_g2 = sum(len(pd.read_csv(f)) for f in glob.glob("results_g2_seed*_*.csv"))
orc = S[S.market == "cap"].groupby("seed").h_oracle.first().astype(float).median()

# C1/C1b
c = pd.concat([pd.read_csv(f) for f in glob.glob("results_cC1_W*_0_9.csv")])
o = c.groupby(["world", "h", "var_form", "T", "K", "type"]).dIV_fit.agg(med="median", iq=iqr).reset_index()
o["material"] = (o.med.abs() > 0.10) & (o.iq < o.med.abs())
cv = o.groupby(["world", "h", "var_form"]).agg(n=("material", "sum"), d=("med", lambda s: s.abs().median()))
cv.reset_index().to_csv("results_cC1_verdict.csv", index=False)
cn = lambda w, f, h=0.12: int(cv.loc[(w, h, f), "n"]); cd = lambda w, f, h=0.12: cv.loc[(w, h, f), "d"]
crow = lambda f, lab: rf"{lab} & {cn('W1',f)}/40 & {cd('W1',f):.2f} & {cn('W2',f)}/40 & {cd('W2',f):.2f} & {cn('W1',f,0.02)}/40 & {cn('W2',f,0.02)}/40 \\"
dist_all = all(cn(w, f) >= 10 for w in ("W1", "W2") for f in ("var", "Tvar", "sd", "Tsd"))

SPEC = dict(one=8, term=6, common=6 * 2 * 4 + 4, stage0=8 * 2 + 1, charges=8, g1=2, g2=4, book=5)
T1 = render(r"""
\subsection{Recovery with a known reference measure: one underlying}
\emph{V1, null.} Market: Black--Scholes, $\sigma=20\%$, no charge. Reference family: geometric Brownian motion. Criteria: median $|\hat\sigma_T-0.20|<0.05$ vol points at every maturity and $\hat h\le0.01$ in at least 8 of 10 seeds. \emph{V2, recovery.} Market: Merton fair value ($\sigma=15\%$, $\lambda_J=0.5$, $\mu_J=-12\%$, $\delta_J=10\%$) plus $hT\,\Capl^*$ with $h=0.12$, the capital from an independent run with $60{,}000$ test paths. Reference family: Merton with the true jump law. Criteria: median $|\hat h-0.12|<0.02$, IQR of $\hat h$ below $0.03$, median $|\hat\sigma_T-0.15|<0.5$ vol points at every maturity. The market is generated by the same functional and fitting procedure: V2 tests the estimator, not the theory, and does not reveal the upward bias of the capital. \emph{V2b} (descriptive): the V2 market read with a reference family without jumps. \emph{V2E} (descriptive): the market is built under an Esscher martingale correction of a physical Merton law with drift $8\%$ ($\lambda_J=<<f'{ep.lamJ_esscher:.3f}'>>$, $\mu_J=<<f'{ep.muJ_esscher:.3f}'>>$) and read with the diffusion-drift correction of Step~2. Ten seeds each; the quotes carry no noise.

These cases were first run with a single $\sigma$. The reading with one $\sigma_T$ per maturity became the main one after the term-structure test below and after an exploratory look at one seed of V2 and V2E; the criteria on $\hat h$ and on V1 were kept. In V2 the tolerance on the volatilities was widened from the original $0.10$ to $0.5$ vol points before the re-run. With the original tolerance V2 fails that part of the criterion at <<nfail>> of the five maturities, where the median error reaches <<f"{verr:.2f}">> vol points; with a single $\sigma$ it is met.

\begin{table}[h]\centering\small
\caption{One underlying: medians over 10 seeds (IQR). The range of $\hat\sigma_T$ is over the five maturities; $\mathcal I_h$ is the useful information on $h$ in \eqref{eq:info}; RMSE in implied-volatility points. The single-$\sigma$ reading is given for comparison. $^\dagger$ Criteria on $\hat h$ met; the original criterion on the volatilities ($0.10$ vol points) is not met, see the text.}\label{tab:recovery}
\setlength{\tabcolsep}{3.5pt}\begin{tabular}{lcccccccc}
\toprule
 & & \multicolumn{4}{c}{one $\sigma_T$ per maturity} & \multicolumn{2}{c}{single $\sigma$} & \\
Case & true $h$ & $\hat h$ & $\hat\sigma_T$ & $\mathcal I_h$ & RMSE & $\hat h$ & RMSE & criteria\\
\midrule
<<drow('V1', 'V1 null', '0')>>
<<drow('V2', 'V2 recovery', '0.12')>>
<<drow('V2b', 'V2b no jumps', '0.12')>>
<<drow('V2E', 'V2E correction rule', '0.12')>>
\bottomrule
\end{tabular}
\end{table}

V1 returns a charge of <<f'{D.h_med["V1", BM]:.3f}'>>, with $\hat h\le0.01$ in <<int(D.n_h_le_001['V1', BM])>> of 10 seeds, and V2 a charge of <<f'{D.h_med["V2", BM]:.3f}'>> for a true value of $0.12$, with median absolute error <<f'{D.h_abs_err["V2", BM]:.3f}'>>. Two results limit the reading. When the market uses a different martingale correction (V2E), the charge is read as <<f'{D.h_med["V2E", BM]:.3f}'>>, more than twice the value used, with a misfit of only <<f'{D.iv_rmse["V2E", BM]:.2f}'>> vol points, and $\hat\sigma_T$ falls with maturity from <<f'{D.s_1M["V2E", BM]:.3f}'>> to <<f'{D.s_2Y["V2E", BM]:.3f}'>> although the true volatility is constant. When the jumps are missing from the reference measure (V2b), the charge is <<f'{D.h_med["V2b", BM]:.3f}'>>, close to the true value by coincidence: the volatilities absorb the error, rising from <<f'{D.s_1M["V2b", BM]:.3f}'>> to <<f'{D.s_2Y["V2b", BM]:.3f}'>> when the true one is $0.15$, and only the misfit, <<f'{D.iv_rmse["V2b", BM]:.1f}'>> vol points, reveals it. A plausible charge is not evidence that the measure is right. Over the <<len(DF.loc[(slice(None), BM), :])>> calibrations with one $\sigma_T$ per maturity the fitted surfaces show <<int(D.n_arb.xs(BM, level=1).sum())>> discrete static-arbitrage violations, no $\hat\sigma_T$ lies at a bound, and $\hat\sigma_T^2T$ always increases with $T$; in V1, $\hat h=0$ in <<int(D.n_h_edge['V1', BM])>> seeds.

\paragraph{The size of the error of $P$.} In V2E the error of the fair value is $\varepsilon=<<f'{PC.eps_V2E_volpts:.2f}'>>$ vol points and that of the capital $\eta=<<f'{PC.eta_V2E:.2f}'>>$. The bound \eqref{eq:adequacy} is <<f'{PC.bound_V2E_by_maturity:.2f}'>>, against an observed error of <<f'{PC.error_V2E_by_maturity:.2f}'>>. In V2 a tolerance of $0.02$ on $h$, with exact capital, allows an error of <<f'{PC.tolerance_V2_by_maturity_volpts:.2f}'>> vol points in the fair value; with a single $\sigma$ it would allow <<f'{PC.tolerance_V2_single_volpts:.2f}'>>. These figures were computed after the experiments.

\paragraph{The calibration objective.} Figure~\ref{fig:map} shows $J(\sigma,h)^{1/2}$, scaled to vol points per option, for the four markets read with a single $\sigma$, the case that can be drawn in two dimensions. With the correct family the minimum falls where the market was built: $(<<f'{OM.sigma_min.V2:.3f}, {OM.h_min.V2:.3f}'>>)$ for $(0.15,0.12)$ in V2 and $(<<f'{OM.sigma_min.V1:.3f}, {OM.h_min.V1:.3f}'>>)$ for $(0.20,0)$ in V1. The level sets are elongated valleys: a higher $\sigma$ raises every fair value and leaves less to be explained by $h$. With a different martingale correction (V2E) the surface keeps a clear minimum away from the values used. With the jumps missing (V2b) the minimum moves close to the bound on $h$ and the error stays near <<f'{OM.err_min.V2b:.0f}'>> vol points. A well-defined minimum is not evidence that the measure is right; the level of the error is informative, and only partly.

Figure~\ref{fig:curves} gives the reason for the minimum. For one option, any $\sigma$ can be matched by $h_i(\sigma)=(C^{\rm mkt}_i-\E^P[H_i](\sigma))/(T_i\,\Capl^*_i(\sigma))$, so a single ask quote cannot separate the two. The curves of different strikes have different slopes. With the correct family the curves of the five maturities meet near the same point, less sharply at short maturities, where the capital charge is small. With a different martingale correction each maturity meets at a different $h$, higher at short maturities; with the jumps missing the curves do not meet. Both figures use one seed, fixed in advance, and are descriptive.

\begin{figure}[p]\centering
\includegraphics[width=.78\textwidth]{figures/fig_objective_map.pdf}
\caption{The calibration objective with a single $\sigma$, one seed. Dots: estimates of 10 seeds.}\label{fig:map}
\end{figure}

\begin{figure}[p]\centering
\includegraphics[width=\textwidth]{figures/fig_objective_curves_maturities.pdf}
\caption{The charge that matches each option as a function of $\sigma$, by maturity, one seed.}\label{fig:curves}
\end{figure}

\paragraph{Why not a single scale.} We built three jump-diffusion markets with the same charge, $0.12$, and a diffusion volatility that is constant, rising ($12\%$ to $16\%$) or falling ($18\%$ to $14\%$) with maturity. Read with one $\sigma$, the charge is recovered only in the constant case; it is <<f'{TV.h_median["rising", "R1"]:.2f}'>> in the rising market and <<f'{TV.h_median["falling", "R1"]:.2f}'>> in the falling one, with little dispersion across seeds, so the error is systematic. The misfit, <<f'{TV.fit_err["falling", "R1"]:.1f}'>> to <<f'{TV.fit_err["rising", "R1"]:.1f}'>> vol points against <<f'{TV.fit_err["constant", "R1"]:.1f}'>>, flags it. With one $\sigma_T$ per maturity and a common $h$ the charge is recovered in all three markets (<<f'{TV.h_median["constant", "R2"]:.3f}, {TV.h_median["rising", "R2"]:.3f} and {TV.h_median["falling", "R2"]:.3f}'>>). The price is precision: in the constant market the interquartile range of $\hat h$ rises from <<f'{TV.h_iqr["constant", "R1"]:.3f}'>> to <<f'{TV.h_iqr["constant", "R2"]:.3f}'>>.

""")
T2 = render(r"""
\subsection{One charge for several underlyings}\label{sec:common}
The charge is read from the market and belongs to those who quote, not to the underlying. We therefore calibrate three synthetic underlyings together, each with its own $\sigma_{a,T}$ and reference measure, and one common $h$: an index type with rising volatility and rare large jumps ($v_a=20\%$), a stock type with falling volatility ($30\%$) and a currency type with constant volatility and small symmetric jumps ($10\%$). Table~\ref{tab:under} gives the parameters. Quotes carry independent noise of $1.5\%$ of $v_a$ in implied volatility, an assumption. Of 40 seeds, 20 fix variances and thresholds and 20 evaluate. An estimate \emph{recovers} the charge if its median absolute error is below $0.02$ and its interquartile range below $0.03$.

\begin{table}[h]\centering\small
\caption{Synthetic underlyings (Merton, drift correction). Diffusion volatility from 1 month to 2 years; the fourth has one quote per maturity.}\label{tab:under}
\begin{tabular}{llcccc}
\toprule
 & Type & $v_a$ & $\sigma_{a,T}$ & $\lambda_J$ & $\mu_J;\ \delta_J$\\
\midrule
A1 & index & $0.20$ & $0.12,\,0.13,\,0.14,\,0.15,\,0.16$ & $0.5$ & $-0.12;\ 0.10$\\
A2 & stock & $0.30$ & $0.30,\,0.285,\,0.27,\,0.25,\,0.235$ & $1.0$ & $-0.06;\ 0.15$\\
A3 & currency & $0.10$ & $0.08$ & $0.8$ & $0;\ 0.04$\\
A4 & few quotes & $0.24$ & $0.20$ & $0.7$ & $-0.08;\ 0.12$\\
\bottomrule
\end{tabular}
\end{table}

\begin{table}[h]\centering\small
\caption{Common charge from three underlyings: medians over 20 evaluation seeds (IQR). In S2 the charge is $0.24$ in the stock type and $0.12$ in the others.}\label{tab:common}
\begin{tabular}{llccc}
\toprule
 & Market & true $h$ & jumps fixed (main) & jumps fitted (control)\\
\midrule
S1 & measures correct & 0.12 & <<cp('S1','PF')>> & <<cp('S1','PL')>>\\
S2 & larger charge in one underlying & 0.12, 0.24 & <<cp('S2','PF')>> & <<cp('S2','PL')>>\\
S3 & jump premium in one underlying & 0.12 & <<cp('S3','PF')>> & <<cp('S3','PL')>>\\
S4 & jump premium in all & 0.12 & <<cp('S4','PF')>> & <<cp('S4','PL')>>\\
S5 & jumps of another shape in all & 0.12 & <<cp('S5','PF')>> & <<cp('S5','PL')>>\\
S6 & jump premium in all, no charge & 0 & <<cp('S6','PF')>> & <<cp('S6','PL')>>\\
\bottomrule
\end{tabular}
\end{table}

\begin{figure}[h]\centering
\includegraphics[width=.86\textwidth]{figures/fig_common_h.pdf}
\caption{Common charge by market and reading: 20 evaluation seeds, median and interquartile range.}\label{fig:common}
\end{figure}

\emph{Pooling.} With the correct measures the pooled estimate is <<f'{CS.h_med["S1", "PF", "pool"]:.3f}'>> for a true charge of $0.12$, with an interquartile range of <<f'{CS.iqr["S1", "PF", "pool"]:.3f}'>> against <<f'{min(CS.iqr["S1", "PF", a] for a in ("A1", "A2", "A3")):.3f}'>> for the best single underlying. \emph{Comparing.} Let $\chi^2_h=\sum_a(\hat h_a-\bar h)^2/\nu_a$, with $\nu_a$ the variance of the charge estimated from underlying $a$ alone and $\bar h$ their precision-weighted mean. With a threshold fixed on the calibration seeds, $\chi^2_h$ rejects in <<CQ['PF','S1']>> of 20 seeds when the charge is common, in <<CQ['PF','S2']>> of 20 when one underlying carries a different charge and in <<CQ['PF','S3']>> of 20 when one measure is wrong. It does not say which of the two is the cause.

\emph{A premium the desk does not include.} If the market carries a jump premium in all three underlyings (Esscher correction), the pooled charge is biased to <<f'{CS.h_med["S4", "PF", "pool"]:.2f}'>>. Fitting the jump intensity and mean of each underlying together with $h$ removes the bias, <<f'{CS.h_med["S4", "PL", "pool"]:.3f}'>>, and returns zero when there is no charge. This holds because the premium stays inside the fitted family. When the jumps of the market have another shape (displaced double exponential, same mean and variance), fitting them makes the charge worse, <<f'{CS.h_med["S5", "PL", "pool"]:.2f}'>> against <<f'{CS.h_med["S5", "PF", "pool"]:.2f}'>> with fixed jumps, in <<int(((CF.PL-.12).abs()>(CF.PF-.12).abs()).sum())>> of 20 seeds, and far more dispersed. By the rule fixed in advance the fitted-jump reading does not become the main one; we report it as a control and use neither as evidence that the measure is right. Fitting the jumps also hides part of a different charge: in S2, $\chi^2_h$ then rejects in <<CQ['PL','S2']>> of 20 seeds. A common $h$ hardly improves the estimates of the jumps themselves: the interquartile range of $\hat\lambda_J$ falls by <<f'{CJ[CJ.param == "lam"].g.min():.0f}'>>\% to <<f'{CJ[CJ.param == "lam"].g.max():.0f}'>>\%, and that of $\hat\mu_J$ rises in two of the three underlyings.

\emph{An underlying with few quotes.} A fourth underlying has one quote per maturity, which fixes its $\sigma_T$; the charge is taken from the liquid ones. The median error on its 35 unquoted options is <<f'{CX.err_med.h_common:.2f}'>> vol points, against <<f'{CX.err_med.no_charge:.2f}'>> with no charge, <<f'{CX.err_med.flat_iv:.2f}'>> with a flat implied volatility and <<f'{CX.err_med.smile_A1:.2f}'>> with the smile of a liquid underlying carried over; it is the smallest in at least <<int(CX.n_h_common_better.min())>> of 20 seeds against each. The tails of the fourth underlying are assumed known, it is assumed to carry the common charge, and its quotes contain no illiquidity premium.

\subsection{Stage 0: can a charge be measured?}\label{sec:stage0}
Stage~0 was tested on the same three underlyings with new seeds, 20 to fix standard errors and thresholds and 20 to evaluate. Rules fixed in advance: a charge declared in at most 3 of 20 seeds in each of E1, E4 and E6; in at least 16 of 20 in E2 and E3; \emph{not evaluable} in all seeds of E8. Table~\ref{tab:stage0} reports the outcome.

\begin{table}[h]\centering\small
\caption{Stage 0 in 20 evaluation seeds: medians of the detectable charge, computed for the fixed-jump reading as registered, and of the two estimates, and counts. For the stage as a whole the detectable charge is about <<f'{2.487*ZC.sd_PL:.2f}'>> (see the text). E8 is an underlying with one quote per maturity. The last column is the warning on the reference measure, which failed.}\label{tab:stage0}
\setlength{\tabcolsep}{4pt}\begin{tabular}{llcccccc}
\toprule
 & Market and measure of the desk & true $h$ & $h_{\rm det}$ (fixed) & jumps fixed & jumps fitted & charge & warning\\
\midrule
<<zrow('E1','jumps; correct')>>
<<zrow('E2','jumps; correct')>>
<<zrow('E3','jumps; correct')>>
<<zrow('E4','jump premium; not included')>>
<<zrow('E5','jump premium; not included')>>
<<zrow('E6','jumps; none in the measure')>>
<<zrow('E7','jumps; none in the measure')>>
<<zrow('E8','one quote per maturity; correct')>>
<<zrow('E9','Black--Scholes; correct')>>
\bottomrule
\end{tabular}
\end{table}

Stage~0 never declared a charge in the four markets built without one, and declared it in <<int(Z.n_charge.E2)>> of 20 seeds for a charge of $0.12$ and in <<int(Z.n_charge.E3)>> of 20 for $0.04$. With one quote per maturity each volatility matches its quote, no information on $h$ is left, and the outcome was \emph{not evaluable} in every seed. The three rules are met. The two readings are needed: with fixed jumps alone, the market with a jump premium and no charge (E4) would have been read as charged in <<n4>> of 20 seeds.

Two parts of the design failed. A warning meant to flag a wrong reference measure, based on the gap between the two readings and on the misfit of the second, gave <<int(Z.n_warning.E2)>> false alarms in 20 seeds of E2 and missed <<20-int(Z.n_warning.E7)>> of 20 in E7; it is not part of the method. A third outcome, \emph{no material charge}, required both upper limits to lie below $0.02$; with the dispersion observed in the fitted-jump reading (standard error <<f'{ZC.sd_PL:.3f}'>>) it could not be reached, so these data do not show that the procedure can establish the absence of a charge. For the same reason $h_{\rm det}$, computed for the main reading, is optimistic for the stage as a whole: with the standard error of the other reading it is about <<f'{2.487*ZC.sd_PL:.2f}'>>, and a charge below that value is detected with less than the stated power. The decision rule was registered with the fixed-jump value and is kept as registered.

""")
tex = T1 + rf"""\paragraph{{Estimator diagnostics}} (10 seeds each, descriptive). \emph{{Fair-value bias.}} Against exact prices, the Hedged Monte Carlo fair value with coefficients fitted and averaged on the same paths has a median error of {b1m[('V1','insample')]:.3f} vol points under geometric Brownian motion and {b1m[('V2','insample')]:.3f} under Merton jumps; cross-fitted, {b1m[('V1','crossfit')]:.3f} and {b1m[('V2','crossfit')]:.3f}. A first version of the estimator without cross-fitting recovered $h$ in V2 with an upward bias; it is superseded. \emph{{Interpolation.}} The spline of the capital in $\sigma$ moves the charge by at most {b2.max():.3f} vol points (median {b2.median():.4f}). \emph{{Correction rule.}} Between the Esscher and the diffusion-drift corrections the fair value differs by a median of {dEH.median():.2f} vol points (maximum {dEH.max():.2f}), more on puts, while the capital charge differs by {dCh.median():.2f}: the rule acts on the fair value, at the scale of the charge itself. The last two diagnostics use the four-instrument hedge family of the first estimator; with the family of Section~\ref{{sec:algo}} the capital under the Esscher correction is higher by a median of {PC.cap_rule_med_pct:.0f}\% ({PC.cap_rule_min_pct:.0f}\% to {PC.cap_rule_max_pct:.0f}\%).
""" + T2 + rf"""
\subsection{{Estimated reference measure}}
\emph{{G1.}} True dynamics: daily GJR-GARCH(1,1) with Student-$t(7)$ innovations. Each of {len(g1)} seeds estimates the model by maximum likelihood on a 10-year simulated history and prices by filtered historical simulation with a free scale $c$; no capital charge. Criterion: median IV RMSE against the true surface below $0.15$ vol points and median $\hat c\in[0.9,1.1]$. Result: median RMSE {g1.iv_rmse_2d.median():.2f} vol points (IQR {iqr(g1.iv_rmse_2d):.2f}), median $\hat c={g1.c_hat_2d.median():.3f}$. \textbf{{The criterion is not met.}}

\emph{{G2.}} Same world with a capital market ($h=0.12$) and a null market ($h=0$); the median difference between the two surfaces is {sig:.2f} vol points. Per seed (5 seeds) the model is estimated on 10- and 30-year histories, $B=10$ parameter vectors are drawn from the asymptotic normal of the estimator, and the set for $h$ is $[q_5,q_{{95}}]$ of the calibrated values. Rules: informative if the set excludes $0$ with width below $0.10$ in at least 4 of 5 seeds; coverage of $0.12$ in at least 4 of 5; the null market excludes $0$ in at most 1 of 5. This experiment predates the estimator corrections above and was re-run unchanged: it reads one underlying with one scale $c$ for all maturities, without cross-fitting and without the bound $h\le1/T_{{\max}}$. With 10 years of history, {int(PC.g2_draws_above_bound_10y)} of the {int(PC.g2_draws_10y)} parameter draws of the capital market give $\hat h$ above that bound; with 30 years, {['none', 'some'][int(PC.g2_draws_above_bound_30y > 0)]}.

\begin{{table}}[h]\centering\small
\caption{{G2, earlier estimator: sets of $\hat h$ under parameter uncertainty of the reference measure (5 seeds).}}\label{{tab:g2}}
\begin{{tabular}}{{lccccc}}
\toprule
History & informative & coverage of $0.12$ & false positives (null) & median width & median $\hat h$ (point)\\
\midrule
10 years & {int(G.loc[10,'informative'])}/5 & {int(G.loc[10,'coverage'])}/5 & {int(G.loc[10,'false_pos'])}/5 & {G.loc[10,'med_width']:.2f} & {G.loc[10,'med_h_point_cap']:.2f}\\
30 years & {int(G.loc[30,'informative'])}/5 & {int(G.loc[30,'coverage'])}/5 & {int(G.loc[30,'false_pos'])}/5 & {G.loc[30,'med_width']:.2f} & {G.loc[30,'med_h_point_cap']:.2f}\\
\bottomrule
\end{{tabular}}
\end{{table}}
With the true dynamics the same code gives a median $\hat h$ of {orc:.3f}. \textbf{{Neither history length is informative.}} The experiment has not been repeated with the estimator of Section~\ref{{sec:algo}}, so the conclusion is established for the earlier version only. With an estimated measure all {int(PC.g2_points_above)} point estimates lie above $0.12$ (five nested histories, two lengths); we report this pattern without a tested explanation. By the rule fixed in advance the method is presented as theory plus synthetic validation, with use conditional on a given reference measure; no alternative specification of the dynamics was tried to rescue the result ({ncal_g2} calibrations, 4 specifications).

\subsection{{Comparison with four scalar dispersion charges}}
With the reference measure known (Merton, and GJR-GARCH with its true parameters; 10 seeds; $60{{,}}000$ test paths), the ES charge $hT\,\Capl^*_K$ is compared with a variance charge, a scalar form suggested by G\^arleanu, Pedersen and Poteshman (2009), and with a standard-deviation charge, the form of the one-period good-deal bound of Cochrane and Sa\'a-Requejo (2000, Proposition~2), in which the price of the hedging residual is proportional to its root mean square, each with and without linear scaling in $T$ and each with its best-fitting scale $\kappa$ (weighted least squares on the ES charge). Only $\kappa$ is refitted, with the volatility held fixed; a rival that also refits the volatility can only come closer in weighted distance. Rule fixed in advance: distinguishable if at least 10 of 40 options differ by more than $0.10$ vol points in the median, with an interquartile range across seeds smaller than that median.

\begin{{table}}[h]\centering\small
\caption{{Options (of 40) on which the rival charge differs materially from the ES charge, and median $|\Delta\mathrm{{IV}}|$ in vol points.}}\label{{tab:c1}}
\begin{{tabular}}{{lcccccc}}
\toprule
 & \multicolumn{{2}}{{c}}{{Merton, $h=0.12$}} & \multicolumn{{2}}{{c}}{{GJR, $h=0.12$}} & \multicolumn{{2}}{{c}}{{$h=0.02$}}\\
Rival charge & options & median & options & median & Merton & GJR\\
\midrule
{crow('var', r'$\kappa\,\mathrm{Var}^*_K$')}
{crow('Tvar', r'$\kappa T\,\mathrm{Var}^*_K$')}
{crow('sd', r'$\kappa\,\sigma^*_K$')}
{crow('Tsd', r'$\kappa T\,\sigma^*_K$')}
\bottomrule
\end{{tabular}}
\end{{table}}
{'Applied as registered, with the volatility held fixed, the rule is passed by every rival at $h=0.12$.' if dist_all else 'Applied as registered, with the volatility held fixed, the rule is not passed by every rival at $h=0.12$ (see the table).'} We do not read this as showing that the charges can be told apart. The comparison favours the ES charge: in Section~\ref{{sec:algo}} it is fitted together with one volatility per maturity, and the rivals here are not. The differences in Table~\ref{{tab:c1}} are therefore upper bounds. With the volatility fixed they are large for the variance charges. For the standard-deviation charge with linear time scaling they are {cd('W1','Tsd'):.2f} and {cd('W2','Tsd'):.2f} vol points, close to the $0.10$ threshold, and we do not claim that it would remain distinguishable after a joint refit; at $h=0.02$, where the rule was not pre-specified, {cn('W1','Tsd',0.02)} and {cn('W2','Tsd',0.02)} of 40 options differ, with median differences of {cd('W1','Tsd',0.02):.2f} and {cd('W2','Tsd',0.02):.2f} vol points. The four rivals are scalar proxies. The demand-based model of G\^arleanu, Pedersen and Poteshman (2009), in which prices depend on demand pressure and on the covariance of the unhedgeable parts across options, is not fitted here, and the comparison says nothing about it. Against homogeneous dispersion charges the ES charge is distinguished by its reading (loss tail only, at a confidence level used in regulation) and its formal properties, not by a surface prediction that data could test.

\paragraph{{Process.}} Criteria and decision rules were written before each run. After independent review the estimator was corrected once (cross-fitting, strike-independent hedge family, capital programme, bound on $h$) and the cases of one underlying and the comparison of charges were re-run with unchanged criteria on $\hat h$. One tolerance, on the volatilities in V2, was widened when the reading changed to one $\sigma_T$ per maturity. Later changes were made knowing earlier results, and we list them. (i) The main reading moved from a single $\sigma$ to one $\sigma_T$ per maturity after the term-structure test. (ii) A pre-specified rule would have archived the joint estimation of jump parameters after the parameter-uncertainty experiment proved uninformative; we reversed that decision knowing that result. (iii) The reading with fixed jumps was kept as the main one after seeing the results of Section~\ref{{sec:common}}, as the rule fixed in advance allowed. (iv) In the tests with several underlyings, one market was redefined before running because its jump law was impossible, and a numerical error in its prices was corrected before its results were read.

Specifications reported: {sum(SPEC.values())}, namely {SPEC['one']} for one underlying (four cases, two readings), {SPEC['term']} in the term-structure test, {SPEC['common']} in the test of the common charge (six markets, two readings, three underlyings and the pool, and four ways of pricing the fourth underlying), {SPEC['stage0']} in Stage~0, {SPEC['charges']} charge comparisons, each at two charge levels, {SPEC['g1']} bases in G1, {SPEC['g2']} in G2, and {SPEC['book']} in the book of Section~\ref{{sec:uses}} (three books and two trades). Superseded and not reported: 14 runs with the first estimator, including two premium-only experiments whose reading relied on a pointwise density bound that does not hold (Section~\ref{{sec:dual}}). No market data exists in this study: test-set evaluations, 0.
"""
open("../paper/results_validation.tex", "w").write(tex)
open("../paper/results_macros.tex", "w").write(rf"\newcommand{{\Ostatic}}{{{PC.static_long_threshold_years:.1f}}}" + "\n")
print("ok")
