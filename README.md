# Pricing unhedgeable tail risk: the implied capital charge in the volatility surface

Alvaro Macías (AFMA Ingeniería SpA) and Jorge P. Zubelli (Khalifa University). Working draft; no market data used.

## Layout
- `paper/` — LaTeX source and PDF of the working paper. `results_validation.tex` and `uses_section.tex` are generated from CSVs; do not edit by hand.
- `sim/` — code and result CSVs (kept together: scripts read and write in this folder).
- `sim/legacy/` — first-estimator scripts and superseded code, kept for the record. `*.bak` files contain known bugs (time grid 1/104, Merton formula); do not use.
- `conference/fmf200/` — 3-page extended abstract submitted to FMF200 (University of Toronto, May 2027) on 19 Dec 2026. Note: as submitted it reported a G2 median width of 0.37; the re-run of 23 Dec gives 0.36.
- `reviews/` — cold review and referee reports on earlier drafts, and the referee prompt.

## Reproduce (Python 3, numpy, scipy, pandas, arch; about 6 h on 2 cores)
```
cd sim
./run_c_queue.sh          # V1, V2, V2b, V2E and the comparison of charges (tc_run_c.py)
./chain.sh                # waits for the above; diagnostics B1-B3, G1, G2
python3 g2_verdict.py
python3 uses_demo.py markets && python3 uses_demo.py desk 0-4 && python3 uses_demo.py desk 5-9
python3 make_results_tex.py && python3 make_uses_tex.py
cd ../paper && pdflatex tail_capital_formulation && pdflatex tail_capital_formulation
```
Seeds are fixed in the scripts. Each script header states its design and decision rules, written before the run.

## Rules
Pre-registration before results; numbers only from `sim/results_*.csv`; at least 10 seeds with median and IQR (G2: 5 seeds by design); null results are reported.
