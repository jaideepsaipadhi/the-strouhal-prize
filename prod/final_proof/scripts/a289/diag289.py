# 289 §1.3 diagnostics for k=1: which term sets n'_1 (IND)
import numpy as np, cnl289 as C
k=1; L=C.lam(1); G=C.Gw(C.gam(1)); x=260.0
XI=C.XI; P=np.exp(-XI**2*C.nu*x); I=np.array([C.Ipm(x,z) for z in XI]); Im,Ip=I[:,0],I[:,1]
N=1.70; prof=np.sqrt(4*np.pi*C.nu*x)/(x*np.sqrt(C.nu)*N); src=1.4557*1.70/(4*np.sqrt(np.pi)*C.nu*np.sqrt(x))
f=lambda arr: src*2*np.trapezoid(P*arr,XI)*prof/(2*np.pi)*C.W(x)
cap=G*(0.5*(Im+Ip)+XI/abs(L**2-XI**2)); K=0.5*(Im/abs(L+XI)+Ip/abs(L-XI))
for nm,a in (("full a_nd",0.1079),("deficit phase removed (M/c+1/R0)",C.M1/0.845+1/C.R),("a_nd=0",0.0)):
    r1=(a*G+1+C.nu*XI**2*G)*K
    print(f"{nm:34s} route1 only {f(r1):.3g}  min(route1,cap) {f(np.minimum(r1,cap)):.3g}")
print("cap only (plain absolute, no regularity)", f"{f(cap):.3g}")
print("g-term only (eps=1)", f"{f(K):.3g}", " low band |xi|<0.05 share of route1:", f"{f(np.where(XI<0.05,(0.1079*G+1)*K,0))/f((0.1079*G+1)*K):.2f}")
