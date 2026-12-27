"""Exploratory linear calculation: information on h under several shapes of sigma(T), one underlying. Seed 80990, outside every design. Run from this folder; needs /tmp/fastcf.so."""
import sys; sys.path.insert(0,".."); sys.argv=["x","none"]
import numpy as np,pandas as pd
from scipy.interpolate import CubicSpline
import fastcap as fc,tc_run_c as t
cg,G,TV=t.cg,t.GRID,t.TVEC; M=np.array(t.MATS); IT=np.repeat(range(5),8); n=np.arange(40)
D=cg.Draws(80_990); P=lambda x:cg.paths(D,"merton",t.theta("merton",x))
se=np.arange(.10,.2401,.01); sc=np.arange(.10,.2401,.02)
E=CubicSpline(se,[fc.crossfit(np.log(P(x)),G) for x in se]); C=CubicSpline(sc,[fc.loadings(P(x),G,.2) for x in sc])
one=np.ones(5); L=np.log(M); k=lambda q:(1-np.exp(-q*M))/(q*M)
F={"constante (1)":[one],"recta en T (2)":[one,M],"recta en raiz T (2)":[one,M**.5],"recta en log T (2)":[one,L],"reversion, vel. fija 1.5 (2)":[one,k(1.5)],
"parabola en T (3)":[one,M,M**2],"parabola en log T (3)":[one,L,L**2],"libre (5)":list(np.eye(5))}
mk=pd.read_csv("../results_term_market.csv"); V2=pd.read_csv("../results_c_market_V2.csv"); VE=pd.read_csv("../results_c_market_V2E.csv")
out=[]
def rep(name,sT,q,extra=None):
    sT=np.array(sT); e=E(sT)[IT,n]; c=C(sT)[IT,n]; d=E(sT,1)[IT,n]+.12*TV*C(sT,1)[IT,n]; x=TV*c
    W=np.array([1/cg.bs_vega(K,T,v) for (T,K,o),v in zip(G,t.iv(q))]); 
    for f,B in F.items():
        A=np.array([b[IT]*d*W for b in B]).T; Q,_=np.linalg.qr(A); pr=lambda v:v-Q@(Q.T@v); xp=pr(x*W); I=xp@xp
        r=dict(mercado=name,forma=f,info=I,sesgo_forma=xp@(d*(sT[IT]-sT.mean())*W)/I)
        if extra is not None: r["sesgo_V2E"]=xp@(extra*W)/I
        out.append(r)
rep("constante",[.15]*5,V2.mkt.values,VE.mkt.values-V2.mkt.values)
for m,s in (("creciente",[.12,.13,.14,.15,.16]),("decreciente",[.18,.17,.16,.15,.14])): rep(m,s,mk[mk.market=={"creciente":"rising","decreciente":"falling"}[m]].mkt.values)
o=pd.DataFrame(out); print(o.pivot(index="forma",columns="mercado",values=["info","sesgo_forma"]).reindex(F).round(3).to_string()); print(o[o.mercado=="constante"][["forma","sesgo_V2E"]].round(3).to_string())
# suavidad: desvio tipico s (puntos de vol) de cada sigma_T respecto de una recta en log T / de un nivel
sT=np.array([.15]*5);e=E(sT)[IT,n];d=E(sT,1)[IT,n]+.12*TV*C(sT,1)[IT,n];x=TV*C(sT)[IT,n];W=np.array([1/cg.bs_vega(K,T,v) for (T,K,o),v in zip(G,t.iv(V2.mkt.values))])
A=np.array([(IT==j)*d*W for j in range(5)]).T
for nm,B in (("nivel",[one]),("recta log T",[one,L])):
    Pn=np.eye(5)-np.linalg.pinv(np.array(B))@np.array(B)
    for s in (.1,.25,.5,1,2):
        for eps in (.3,):
            H=A.T@A/(eps/100)**2+Pn/(s/100)**2; g=A.T@(x*W)/(eps/100)**2; I=((x*W)@(x*W)/(eps/100)**2-g@np.linalg.solve(H,g))*(eps/100)**2
            y=(VE.mkt.values-V2.mkt.values)*W; b=(x*W)@y/(eps/100)**2-g@np.linalg.solve(H,A.T@y/(eps/100)**2); print(nm,"desvio permitido",s,"info",round(I,3),"sesgo V2E",round(b/(I/(eps/100)**2),3))
