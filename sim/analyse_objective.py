"""Minimum of J on the grid and dispersion of the per-option curves. Reads CSVs only."""
import numpy as np, pandas as pd
import calibrate_hmc_grid as cg
G=cg.GRID
key=lambda d:d.set_index(["T","K","type"]).loc[[(round(T,4),K,"call" if c else "put") for T,K,c in G]]
CASES={"V1":("gbm",.20,0.),"V2":("merton",.15,.12),"V2E":("merton",.15,.12),"V2b":("gbm",.15,.12)}
H=np.round(np.arange(0,.5001,.001),3)
def load(case):
    fam,s0,h0=CASES[case]
    mk=np.array([cg.bs(K,T,.2,c) for T,K,c in G]) if case=="V1" else key(pd.read_csv(f"results_c_market_{case}.csv")).mkt.values
    w=np.array([1/cg.bs_vega(K,T,cg.bs_iv(m,K,T,c))**2 for (T,K,c),m in zip(G,mk)])
    d=pd.read_csv(f"results_objective_{fam}.csv");S=np.sort(d.sigma.unique())
    E=np.array([key(d[d.sigma==s]).EH.values for s in S]);X=np.array([(lambda q:(q.cap*[g[0] for g in G]).values)(key(d[d.sigma==s])) for s in S])
    r=mk-E
    J=np.array([[100*np.sqrt(np.sum(w*(r[i]-h*X[i])**2)/40) for h in H] for i in range(len(S))])
    return S,J,r/X,s0,h0
if __name__=="__main__":
    out=[]
    for c in CASES:
        S,J,hi,s0,h0=load(c);i,j=np.unravel_index(J.argmin(),J.shape);k=np.argmin(abs(S-s0))
        one=[q for q,g in enumerate(G) if g[0]==1.]
        sp=hi[:,one].max(1)-hi[:,one].min(1)
        run=pd.read_csv(f"results_c_{c}_0_9.csv").iloc[0]
        out.append([c,s0,h0,S[i],H[j],J[i,j],J[k,np.argmin(abs(H-h0))],S[sp.argmin()],sp.min(),run.sigma_hat,run.h_hat,run.iv_rmse_volpts])
    o=pd.DataFrame(out,columns="case sigma_true h_true sigma_min h_min err_min err_at_true sigma_tightest range_h_1y sigma_run h_run rmse_run".split())
    o.to_csv("results_objective_minima.csv",index=False);print(o.round(4).to_string())
