"""Per-option curves h_i(sigma) and the minimum of J restricted to each maturity (8 options). Extension of
research/objective-surface-design.md requested 2026-12-24 after the first figure; descriptive, no new simulation.
Reads results_objective_*.csv and market CSVs. sigma interpolated by cubic spline to steps of 0.001."""
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.interpolate import CubicSpline
import calibrate_hmc_grid as cg
from analyse_objective import key, CASES, G
plt.rcParams.update({"font.size":8.5,"axes.spines.top":False,"axes.spines.right":False,"axes.edgecolor":"#999999","axes.labelcolor":"#191919","text.color":"#191919","xtick.color":"#666666","ytick.color":"#666666"})
BL,OR,INK="#257de0","#f47230","#191919"
S=np.round(np.arange(.14,.2201,.001),3);H=np.round(np.arange(0,.5001,.001),3)
MAT=[g for g in cg.MATS];NAME=["1 month","3 months","6 months","1 year","2 years"]
ROW={"V2":"V2: correct family","V2E":"V2E: other martingale\ncorrection","V2b":"V2b: jumps missing"}
fig,ax=plt.subplots(3,5,figsize=(9.6,6.2),sharex=True,sharey=True,constrained_layout=True);out=[]
for i,c in enumerate(ROW):
    fam,s0,h0=CASES[c];mk=key(pd.read_csv(f"results_c_market_{c}.csv")).mkt.values
    w=np.array([1/cg.bs_vega(K,T,cg.bs_iv(m,K,T,o))**2 for (T,K,o),m in zip(G,mk)])
    d=pd.read_csv(f"results_objective_{fam}.csv");n=np.sort(d.sigma.unique());t=np.array([g[0] for g in G])
    E=CubicSpline(n,[key(d[d.sigma==s]).EH.values for s in n])(S);X=CubicSpline(n,[key(d[d.sigma==s]).cap.values*t for s in n])(S)
    r=mk-E
    for j,T in enumerate(MAT+[None]):
        q=np.arange(40) if T is None else np.where(t==T)[0]
        J=np.array([100*np.sqrt((w[q]*(r[a][q]-H[:,None]*X[a][q])**2).sum(1)/len(q)) for a in range(len(S))])
        a,b=np.unravel_index(J.argmin(),J.shape)
        hs=r[:,q]/X[:,q];k=np.argmin(abs(S-s0))
        out.append([c,"all" if T is None else NAME[j],S[a],H[b],J[a,b],J[k,np.argmin(abs(H-h0))],hs[k].min(),hs[k].max(),S[a] in(S[0],S[-1]) or H[b]==H[-1] or H[b]==0])
        if T is None: continue
        z=ax[i,j]
        for m in q:
            z.plot(S,r[:,m]/X[:,m],color=OR if G[m][2] else BL,lw=1.1,label="Calls" if G[m][2] else "Puts")
        z.axhline(0,color="#cccccc",lw=.8,zorder=0)
        z.scatter([s0],[h0],marker="X",s=60,color=INK,edgecolor="white",zorder=5,label="Value used to build the market")
        z.scatter([S[a]],[H[b]],marker="o",s=34,facecolor="white",edgecolor=INK,linewidth=1.3,zorder=6,label="Minimum of J, this maturity only")
        if i==0:z.set_title(NAME[j],loc="left",fontsize=9)
        if i==2:z.set_xlabel("σ")
        z.set_xlim(.138,.222);z.set_ylim(-.4,1);z.set_xticks([.14,.18,.22])
    ax[i,0].set_ylabel(ROW[c]+"\n\nh")
hd,lb=ax[0,0].get_legend_handles_labels();u=dict(zip(lb,hd));fig.legend(u.values(),u.keys(),loc="outside upper left",ncol=4,frameon=False)
for e in("pdf","png"):fig.savefig(f"../paper/figures/fig_objective_curves_maturities.{e}",dpi=170)
o=pd.DataFrame(out,columns="case maturity sigma_min h_min err_min err_at_true h_i_low_at_true_sigma h_i_high_at_true_sigma at_edge".split());o.to_csv("results_objective_minima_maturity.csv",index=False);print(o.round(3).to_string())
