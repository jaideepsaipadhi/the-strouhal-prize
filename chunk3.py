"""Chunk 3: J2 terms at n=0 (Props 3.12-3.14), linearised about the Oseen wake (lever 2), + totals.
n=0: uN4 = J2[K12,Q] (Poisson), vN4 = -J2[K13,Q] (conj. Poisson), uN5 = J2[EK2,P] - J2[EK3,Q] (K3 = -K6),
     wN4 = -J2[E(K1+K6),P] - J2[EK2,Q], vN8 = wN4, vN5 = 0.   J2[K,f](x) = ∫_x^∞ K(x~-x) f(x~) dx~, (EK)(t)=e^{-t}K(t)."""
import math, numpy as np, sys
src=open('/root/cyl/lever2.py').read().replace("for x0 in [1e10,1e12,1e13,1e14]:","for x0 in []:")
exec(src)
def J2(nm,Fn,s,x,E,dv=0,n=700,FF=None):
    FF=FF or F
    u=np.logspace(-10,math.log10(x)+6,n); xt=x+u; X=np.sqrt(1+xt*xt); best=np.full(u.shape,np.inf)
    for a in AS:
        if 1/a > 1+1/s-1e-12 or 1/a < 1/s: continue
        b=1/(1+1/s-1/a)
        for mk,mf in ([(0,0)] if dv==0 else [(1,0),(0,1)]):
            with np.errstate(all='ignore'):
                val=Knorm(nm,mk,a,u)*FF(Fn,b,X,mf)*(np.exp(-u) if E else 1)
            best=np.minimum(best,np.nan_to_num(val,nan=np.inf))
    return np.trapezoid(best,u)
T2={'w':[('K1','P',1),('K6','P',1),('K2','Q',1)],
    'u':[('P','Q',0),('K2','P',1),('K6','Q',1)],
    'v':[('Qc','Q',0),('K1','P',1),('K6','P',1),('K2','Q',1)]}
def N2(x0,FF):
    xs=x0*np.concatenate([1+np.logspace(-6,0,20),np.logspace(math.log10(2.01),5,30)]); rows={}
    for lab,fld,s,sig,dv in C:
        rows[lab]=max(math.sqrt(1+x*x)**sig*sum(J2(k,f,s,x,E,dv,FF=FF) for k,f,E in T2[fld]) for x in xs)
    return sum(rows.values()),rows
Nfull=lambda x0: 3.2e4/math.sqrt(x0)   # generic |||N(W)||| bound (J1, chunk 2); J2 generic added below
for x0 in [1e11,1e12,1e13,1e14]:
    l1,_=Nlin(x0); l2,r2=N2(x0,Flin)
    F=Fres; e1,_=Nlin(x0); e2,_=N2(x0,Fres); F=Flin
    g2,_=N2(x0,lambda n,b,X,d=0: (uinf if n=='P' else vinf)(X)*(om(b,X) if d==0 else dom(b,X))+(0 if d==0 else ((udr if n=='P' else vdr)(X)*om(1/(1/b-1/r),X) if 1/b>1/r else np.inf)))
    Nl=l1+l2; Res=e1+e2; Ng=Nfull(x0)+g2
    top=sorted(r2.items(),key=lambda kv:-kv[1])[:2]
    # allowed C1*delta: need Nl + 2 Ng R_W < 1 with R_W = (C1δ + Res)/(1-Nl)  (use margin 0.9)
    RWmax=(0.9-Nl)/(2*Ng) if Nl<0.9 else 0; c1d=RWmax*(1-Nl)-Res
    print(f"x0={x0:.0e} ({x0/30:.1e} radii): N_lin J1 {l1:.3g} + J2 {l2:.3g} = {Nl:.3g} | resid {Res:.3g} | N_gen {Ng:.3g} | allowed C1δ {c1d:.3g} | J2 top {top}")
