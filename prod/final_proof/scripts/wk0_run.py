# wk0_run.py -- k=0: (A) Oseen inverse Y->X_g pointwise response, (B) 2x2 block majorant of the
# wake operator K u = E*div(vbar u + u vbar) restricted to |y|>=R1.  FLOAT/IND.
# usage: python wk0_run.py R1 g
import numpy as np, json, sys, time
from wk0_kernel import *
R1=float(sys.argv[1]); g=float(sys.argv[2])
pts=([(X,0.) for X in (2*R1,1e3,4e3,1.6e4)] if R1<5e3 else [(X*R1,0.) for X in (1.2,2,4,16)]+[(2*R1,2*np.sqrt(nu*2*R1))])+([] if R1>=5e3 else [])+[(1e3,2*np.sqrt(nu*1e3)),(1.6e4,2*np.sqrt(nu*1.6e4)),(1e3,200.),(0.,1e3),(-1e3,0.)]
pts=[p for p in pts if np.hypot(*p)>=R1]
w=[W,lambda y1,y2:w2(y1,y2,g)]
out=[];t0=time.time()
for (X1,X2) in pts:
    Rm=60*max(abs(X1),abs(X2),100)
    rho,th=grid(X1,X2,Rm); P,T=np.meshgrid(rho,th,indexing='ij')
    z1=P*np.cos(T); z2=P*np.sin(T); y1=X1-z1; y2=X2-z2
    D=dE(z1,z2); v=vbar(y1,y2); ww=[w[0](y1,y2),w[1](y1,y2)]
    I=lambda f: float(np.trapezoid(np.trapezoid(f*P,th,axis=1),rho))
    m1=np.hypot(y1,y2)>=1; mR=np.hypot(y1,y2)>=R1
    rec={'x':[X1,X2]}
    for i in range(2):
        rec[f'A{i+1}']=float(w[i](X1,X2))*I(m1*sum(abs(D[i][j][l]) for j in range(2) for l in range(2))/W(y1,y2)**2)
        for mm in range(2):      # block K_{i<-m}: coefficient of |u_m|
            for l in range(2):   # derivative direction
                c=0
                for j in range(2):
                    if l==mm: c=c+abs(D[i][j][l])*abs(v[j])
                    if j==mm: c=c+abs(D[i][j][l])*abs(v[l])
                rec[f'K{i+1}{mm+1}d{l+1}']=float(w[i](X1,X2))*I(mR*c/ww[mm])
            rec[f'K{i+1}{mm+1}']=rec[f'K{i+1}{mm+1}d1']+rec[f'K{i+1}{mm+1}d2']
    out.append(rec)
    print(f"x=({X1:6.0f},{X2:6.1f}) A1 {rec['A1']:6.2f} A2 {rec['A2']:7.2f} | K11 {rec['K11']:.3f} (d1 {rec['K11d1']:.3f}) K12 {rec['K12']:.3f} K21 {rec['K21']:.3f} K22 {rec['K22']:.3f} [{time.time()-t0:.0f}s]",flush=True)
json.dump(out,open(f"wk0_run_R{int(R1)}_g{g}.json","w"),indent=1)
