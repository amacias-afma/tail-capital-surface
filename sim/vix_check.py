"""Effect of the capital charge on a VIX-type index: exploratory calculation, descriptive, no rule fixed in advance.
One maturity (1 month), strikes 60 to 130 by 2.5, Merton measure of V2, 10 seeds (99000+s). The index uses the Cboe weights dK/K^2.
Quotes: ask = E[H] + hT Cap*(H); bid = E[H] - hT Cap*(-H); mid; and the whole strip priced as one sold book.
-> results_vix_check.csv"""
import numpy as np, pandas as pd
import fastcap as fc, calibrate_hmc_grid as cg, tc_run_c as t
T, h0, th = fc.MATS[0], .12, t.theta("merton", .15); F = 100 * np.exp(.03 * T); K = np.arange(60., 130.01, 2.5); K0 = K[K <= F][-1]; dK = np.full(len(K), 2.5)
W = dK / K ** 2; opt = [[(T, k, False)] if k < K0 else [(T, k, True)] if k > K0 else [(T, k, False), (T, k, True)] for k in K]
TRUE = cg.TRUE_B
fair = np.array([np.mean([cg.merton(k, T, o, .15, TRUE["lam"], TRUE["mu"], TRUE["delta"]) for _, k, o in g]) for g in opt])
idx2 = lambda q: 2 / T * np.exp(.03 * T) * (W * q).sum() - (F / K0 - 1) ** 2 / T
def cap(G, H):
    a = fc.es_fit(G[:fc.NTR], H[:fc.NTR]); L = H[fc.NTR:] - G[fc.NTR:] @ a; return fc.es_ru(L) - L.mean()
rows = []
for s in range(10):
    S = cg.paths(cg.Draws(99_000 + s), "merton", th); X = S * np.exp(-.03 * fc.DT * np.arange(S.shape[1])); G = fc.gains(S, X, T, .20); ST = S[:, int(round(T / fc.DT))]
    H = np.array([np.mean([fc.payoff(ST, *o) for o in g], axis=0) for g in opt]); ca = np.array([cap(G, x) for x in H]); cb = np.array([cap(G, -x) for x in H]); B = cap(G, W @ H)
    for h in (.04, .08, .12):
        v = dict(fair=idx2(fair), ask=idx2(fair + h * T * ca), bid=idx2(fair - h * T * cb), mid=idx2(fair + h * T * (ca - cb) / 2), book=idx2(fair) + 2 * np.exp(.03 * T) * h * B)
        rows.append([s, h, *[100 * np.sqrt(x) for x in v.values()], (W * ca)[K < K0].sum() / (W * ca).sum(), (W * fair)[K < K0].sum() / (W * fair).sum()])
d = pd.DataFrame(rows, columns="seed h fair ask bid mid book put_share_capital put_share_fair".split()); d.to_csv("results_vix_check.csv", index=False)
if __name__ == "__main__": print(d.groupby("h").median().round(3).to_string()); print((d.groupby("h").ask.quantile(.75) - d.groupby("h").ask.quantile(.25)).round(3).to_dict())
