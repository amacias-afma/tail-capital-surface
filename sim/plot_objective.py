"""Figures of J(sigma, h) from CSVs (objective_surface.py, results_c_*). Writes ../paper/figures/fig_objective_*.pdf|png"""
import os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from scipy.interpolate import RectBivariateSpline
from analyse_objective import load, CASES, H, G
plt.rcParams.update({"font.size":9,"axes.spines.top":False,"axes.spines.right":False,"axes.edgecolor":"#999999","text.color":"#191919","axes.labelcolor":"#191919","xtick.color":"#666666","ytick.color":"#666666"})
BL,OR,INK,MU="#257de0","#f47230","#191919","#666666"
os.makedirs("../paper/figures",exist_ok=True)
T={"V1":"V1: no charge, correct family","V2":"V2: charge 0.12, correct family","V2E":"V2E: different martingale correction","V2b":"V2b: jumps missing (h axis to 0.5)"}
lv=[0,.25,.5,1,2,4,8,30];cm=ListedColormap(["#ffffff","#cce3fd","#9dc8f7","#6aabf1","#338ced","#2370cd","#0f4a96"])
fig,ax=plt.subplots(2,2,figsize=(7.2,6.3),constrained_layout=True)
for a,c in zip(ax.flat,T):
    S,J,hi,s0,h0=load(c);top=.5 if c=="V2b" else .25
    s=np.linspace(.14,.22,321);h=np.linspace(0,.5,501)
    Z=RectBivariateSpline(S,H,J)(s,h).T
    im=a.contourf(s,h,Z,levels=lv,cmap=cm,norm=BoundaryNorm(lv,cm.N))
    a.contour(s,h,Z,levels=lv[1:-1],colors="#ffffff",linewidths=.6)
    r=pd.read_csv(f"results_c_{c}_0_9.csv")
    a.scatter(r.sigma_hat,r.h_hat,s=9,color=INK,edgecolor="none",linewidth=0,zorder=6,clip_on=False,label="Estimate, 10 seeds")
    a.scatter([s0],[h0],marker="X",s=190,color=OR,edgecolor="white",linewidth=1,zorder=5,clip_on=False,label="Value used to build the market")
    a.set(xlim=(.14,.22),ylim=(0,top));a.set_title(T[c],loc="left",fontsize=9.5)
for a in ax[1]:a.set_xlabel("σ")
for a in ax[:,0]:a.set_ylabel("h")
fig.legend(*ax[0,0].get_legend_handles_labels(),loc="outside upper left",ncol=2,frameon=False)
cb=fig.colorbar(im,ax=ax,shrink=.7,ticks=lv[:-1]);cb.set_label("Weighted pricing error (vol points)");cb.outline.set_edgecolor("#999999");cb.outline.set_linewidth(.6)
for e in("pdf","png"):fig.savefig(f"../paper/figures/fig_objective_map.{e}",dpi=170)
one=[q for q,g in enumerate(G) if g[0]==1.]
fig,ax=plt.subplots(1,3,figsize=(7.6,3.5),sharey=True,constrained_layout=True)
for a,c in zip(ax,("V2","V2E","V2b")):
    S,J,hi,s0,h0=load(c)
    for q in one:
        a.plot(S,hi[:,q],color=OR if G[q][2] else BL,lw=1.4,label=("Calls" if G[q][2] else "Puts") if G[q][1] in(70,105) else None)
    a.axhline(0,color="#cccccc",lw=.8,zorder=0)
    a.scatter([s0],[h0],marker="X",s=80,color=INK,edgecolor="white",zorder=5,label="Value used to build the market")
    a.set_title(T[c].replace(" (h axis to 0.5)"," from the family"),loc="left",fontsize=8.5);a.set_xlabel("σ");a.set_xlim(.136,.226);a.set_ylim(-.4,1)
ax[0].set_ylabel("h that prices the option exactly")
fig.legend(*ax[0].get_legend_handles_labels(),loc="outside upper left",ncol=3,frameon=False)
for e in("pdf","png"):fig.savefig(f"../paper/figures/fig_objective_curves.{e}",dpi=170)
