# Referee Report (MATHEMATICIAN)

**File reviewed:** `tail_capital_formulation.pdf`

---

# Summary

The paper proposes a pricing functional in which the ask price of an option is defined as the infimum, over a family of hedging strategies, of a convex combination of expected residual loss and Expected Shortfall. Under martingale scenarios the price decomposes into a "fair value" plus a multiple of an irreducible tail-capital term, and the parameter λ is interpreted as a cost of regulatory capital. The paper proves several structural properties (convexity in strike, absence of butterfly arbitrage, put-call parity, dual representation) and develops a calibration procedure validated on synthetic markets. The authors explicitly acknowledge that theory is still under development and that all empirical validation assumes either a known physical measure or shows that estimation of that measure currently fails.

---

# Findings (ranked by severity)

---

## FATAL 1 — Proposition 2 does **not** establish the decomposition for computed prices

**Location**

Section 3, Proposition 2, equations (6)–(7). 

**Defect**

The proposition proves

\[
C(K)=E_P[H_K]+\lambda\,Cap_K^*
\]

for the **exact** optimization problem.

However, essentially all numerical results later in the paper replace

- \(E_P[H_K]\) by a Hedged Monte Carlo estimator;
- \(Cap_K^*\) by an LP solved on finite samples and evaluated out-of-sample.

No theorem shows that

- the computed estimator converges,
- the decomposition survives discretization,
- interpolation in σ preserves convexity,
- optimization error cannot bias λ.

The theoretical decomposition therefore does not automatically justify the numerical estimator.

**Failure scenario**

Suppose HMC underestimates \(E[H]\) by 0.5%.

Then

\[
\hat\lambda
=
\frac{C^{mkt}-\widehat E[H]}
{\widehat{Cap}^*}
\]

is systematically biased upward.

Nothing in Proposition 2 prevents this.

Thus the paper's interpretation of estimated λ is not mathematically established.

**Severity**

**FATAL**

The decomposition is the conceptual foundation of the calibration procedure.

**Suggested remedy**

Prove consistency (or finite-sample error bounds) for the numerical estimator, or explicitly weaken all conclusions to the exact optimization problem only.

---

## FATAL 2 — The "largest pricing measure" dual is only proved on finite probability spaces

**Location**

Section 6, Proposition 5. 

**Defect**

The title and discussion strongly suggest a general pricing representation.

The proof, however, assumes

> "Take Ω finite..."

and then applies Sion's minimax theorem.

Nothing extends this to

- continuous state spaces,
- Brownian motion,
- Lévy models,
- diffusion limits,

which are exactly the models used elsewhere.

The dual representation therefore holds only in a finite-dimensional LP.

**Failure scenario**

Infinite-dimensional \(L^1\) spaces generally require

- weak compactness,
- Fatou property,
- lower semicontinuity,
- measurable selection,

none of which are addressed.

The proposition therefore cannot presently support statements about continuous-time models.

**Severity**

**FATAL**

One of the paper's principal theoretical contributions is only proved in a much smaller setting than implied.

**Suggested remedy**

Restrict every statement explicitly to finite scenario sets or provide an infinite-dimensional proof.

---

## MAJOR 1 — Existence of minimizers is never proved

**Location**

Definition 1 and throughout Sections 2–5. 

**Defect**

The price is defined as

\[
\inf_{\phi\in\Phi}\rho_\lambda(X_K(\phi)).
\]

Only finiteness is proved.

Existence is never established.

Later statements repeatedly refer to

- optimal hedges,
- minimizing hedges,
- equality of optimizer sets,

which require attainment.

No compactness,
coercivity,
or weak lower semicontinuity argument appears.

**Failure scenario**

Infinite-dimensional convex optimization commonly has finite infimum but no minimizer.

Then

"set of optimal hedges"

is empty.

**Severity**

MAJOR

**Suggested remedy**

Either prove existence or replace optimizer statements by statements about minimizing sequences.

---

## MAJOR 2 — Assumption 1 may fail even under economically reasonable models

**Location**

Assumption 1. 

**Defect**

The paper requires

\[
\rho_\lambda(-G(\phi))\ge0
\]

for every admissible hedge.

This is a very strong restriction.

The paper never characterizes when it actually holds.

**Counterexample**

Take

- λ≈0,
- positive equity risk premium,
- buy-and-hold stock.

Then

\[
E[G]>0
\]

while

ES−E

is arbitrarily small over short horizons.

Assumption 1 fails.

Thus the admissible parameter region is much narrower than suggested.

**Severity**

MAJOR

---

## MAJOR 3 — Theorem 1 proves only static strike arbitrage

**Location**

Section 4. 

**Defect**

The theorem establishes

- monotonicity,
- convexity,
- vertical spreads,
- butterfly arbitrage.

The abstract states

> "prices are free of butterfly and spread arbitrage"

without qualifying the class.

Calendar arbitrage,

joint maturity consistency,

surface consistency,

martingale consistency

are not proved.

Indeed Section 10 later lists calendar monotonicity as open.

The abstract therefore overstates the scope.

**Severity**

MAJOR

---

## MAJOR 4 — Proposition 4 assumes positive irreducible capital without proving it

**Location**

Section 5. 

**Defect**

Uniqueness of implied λ requires

\[
Cap_K^*>0.
\]

The paper gives examples where

\[
Cap_K^*=0,
\]

including complete markets and strike wings.

No characterization of where positivity holds is provided.

Hence uniqueness exists only on an unknown subset.

**Severity**

MAJOR

---

## MAJOR 5 — The interpolation step has no mathematical justification

**Location**

Section 8.5. 

**Defect**

Capital is computed on a sparse volatility grid and interpolated by cubic splines.

No proof shows that spline interpolation preserves

- convexity,
- monotonicity,
- positivity,
- continuity of derivatives.

Spline overshoot is well known.

Thus numerical optimization may not correspond to the theoretical functional.

**Severity**

MAJOR

---

## MAJOR 6 — Identification theorem ignores estimation error in denominator

**Location**

Equation (11), Proposition 4. 

**Defect**

The Lipschitz bound

\[
|\hat\lambda(c_1)-\hat\lambda(c_2)|
\le
1/Cap^*
\]

treats \(Cap^*\) as exact.

The estimator actually uses

\[
\widehat{Cap}^*.
\]

Random denominator error can dominate numerator error.

No stability theorem addresses this.

**Severity**

MAJOR

---

## MINOR findings

### MINOR 1

The paper repeatedly says

"for any dynamics"

while proofs require martingale scenarios or finite spaces.

This wording should be narrowed.

---

### MINOR 2

Theorem 1 depends on Proposition 1 for finiteness, but Proposition 1 itself depends critically on Assumption 1. This dependence could be emphasized more clearly.

---

### MINOR 3

Many references remain explicitly marked "[unv.]". The draft correctly discloses this, but publication would require verification.

---

# Not evaluated

The following could not be evaluated from the manuscript alone.

1. Correctness of the HMC implementation.
2. Correctness of the LP implementation.
3. Numerical convergence.
4. CSV outputs.
5. Reproducibility of synthetic experiments.
6. Whether all reported numerical values match source code.
7. Whether every theorem remains valid after interpolation.
8. Literature priority claims (explicitly marked unverified by the authors).

---

# What holds

Several aspects are mathematically solid.

- Proposition 1 correctly establishes finiteness assuming Assumption 1. 
- The proof of strike convexity in Theorem 1 is elegant and uses only convexity of the payoff and convexity of the risk functional. 
- Put–call parity is proved cleanly through translation invariance and hedge translation. 
- The manuscript is unusually transparent about current limitations, explicitly stating that the theory is unfinished and that estimated-\(P\) validation presently fails.  
- The synthetic experiments include predefined success criteria rather than post-hoc interpretation, which improves credibility. tail_capital_formulation.pdf

---

# If I am right and the authors are wrong

The most damaging consequence is that the paper has established properties of an **ideal optimization problem**, while the empirical calibration is performed on a **different numerical object** whose theoretical relationship to that optimization problem has not been proved. If so, the central interpretation of the estimated parameter λ as a capital charge is not mathematically justified.

---

# Recommendation

**Major Revision**

This is an ambitious manuscript containing several interesting ideas and some elegant convex-analysis arguments. The draft is also commendably honest about its unfinished state. Nevertheless, in its current form, the mathematical foundations are incomplete. The principal decomposition theorem is established only for the exact optimization problem, while all empirical conclusions rely on approximate numerical procedures whose consistency is not analysed. The dual representation is proved only on finite scenario spaces despite being discussed in a much broader context, optimizer existence is not established, and several identification results depend on positivity assumptions that are not characterized. These issues affect the core claims rather than peripheral details. I would therefore recommend **major revision** rather than acceptance. A strengthened theoretical treatment could make the contribution substantially stronger.

**FATAL findings:** **2**

**MAJOR findings:** **6**