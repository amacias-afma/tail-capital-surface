"""Exploratory linear calculation: several underlyings, own sigma(T), common h. Grids of seed 90, outside every design. Run from this folder."""
import sys; sys.path.insert(0,"..")
import numpy as np,pandas as pd,itertools,common_h_test as c
M=np.array(c.MATS);IT=c.IT;TV=c.TV;n=np.arange(40);L=np.log(M);one=np.ones(5)
F={"constante":[one],"recta log T":[one,L],"parabola log T":[one,L,L**2],"libre":list(np.eye(5))}
mk=pd.read_csv("../results_common_h_market.csv");Q={}
for i in (1,2,3):
    a=c.A[i];z=np.load(f"grid_{i}_90.npz");E=c.CubicSpline(a["sE"],z["E"]);C=c.CubicSpline(a["sC"],z["C"]);s=np.array(a["sT"])
    p=lambda f,nu=0:f(s,nu)[IT,n]
    m=mk[(mk.asset==i)&(mk.law=="desk")];e=mk[(mk.asset==i)&(mk.law=="esscher")];k=mk[(mk.asset==i)&(mk.law=="kou")]
    q=m.EH.values+.12*TV*m.cap.values;iv=np.array([c.bs_iv(v,g) for v,g in zip(q,a["grid"])]);W=np.array([1/(c.cg.bs_vega(g[1],g[0],v)*a["se"]) for g,v in zip(a["grid"],iv)])
    f=lambda r:(r.EH.values-m.EH.values+.12*TV*(r.cap.values-m.cap.values))*W
    Q[i]=dict(d=(p(E,1)+.12*TV*p(C,1))*W,x=TV*p(C)*W,s=s,ess=f(e),kou=f(k))
rows=[]
for S in ((1,),(2,),(3,),(1,2),(1,3),(2,3),(1,2,3)):
    x=np.concatenate([Q[i]["x"] for i in S]);N=len(x)
    for f,B in list(F.items())+[("pendiente comun log T",None),("forma libre comun",None)]:
        col=[]
        for j,i in enumerate(S):
            def put(b,i=i,j=j):
                v=np.zeros(N);v[40*j:40*j+40]=b[IT]*Q[i]["d"];return v
            if B: col+=[put(b) for b in B]
            else: col.append(put(one*Q[i]["s"].mean()))
        if not B:
            for b in ([L] if "pend" in f else list(np.eye(5)[1:])): col.append(np.concatenate([(b*Q[i]["s"].mean())[IT]*Q[i]["d"] for i in S]))
        q,_=np.linalg.qr(np.array(col).T);xp=x-q@(q.T@x);I=xp@xp
        b=lambda v:xp@v/I
        frm=np.concatenate([Q[i]["s"][IT]*Q[i]["d"] for i in S])
        rows.append(["+".join(f"A{i}" for i in S),f,I**-.5,b(frm),b(np.concatenate([Q[i]["ess"] for i in S])),b(np.concatenate([Q[i]["kou"] for i in S]))])
o=pd.DataFrame(rows,columns="activos forma sd_h err_forma err_esscher err_kou".split());o.to_csv("results_curve_several_underlyings.csv",index=False)
for v in o.columns[2:]: print(v);print(o.pivot(index="forma",columns="activos",values=v).reindex(list(F)+["pendiente comun log T","forma libre comun"])[["A1","A2","A3","A1+A2","A1+A3","A2+A3","A1+A2+A3"]].round(4).to_string())
