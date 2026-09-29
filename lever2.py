"""Lever 2: re-centre on the Oseen wake U_a (u_a = a1 G, v_a = ω_a = a1 (y/2x) G, G = e^{-y^2/4x}/sqrt(4πx)).
U_a is an exact solution of van Baalen's linear (Oseen, n=0) evolution, so W = U - U_a satisfies
W = L(δdata) + N(U_a) + B(U_a,W) + N(W).  Contraction: N_lin(x0) + 2 N(x0) R_W < 1, where
N_lin = operator bound of W -> B(U_a,W) using the ACTUAL component sizes of U_a (not |||U_a|||).
a1 = momentum deficit = C_D * λ = 1.42*30 = 42.7 (paper units, Re=60)."""
import math, numpy as np, sys
exec(open('/root/cyl/tally_J1.py').read().split('# ---- components')[0])
a1=float(sys.argv[1]) if len(sys.argv)>1 else 42.7
ua_inf=lambda X:a1/math.sqrt(4*math.pi)*X**-.5
def oma(b,X):  # ||ω_a||_b (= ||v_a||_b = ||∂y u_a||_b)
    L1,L2,Li=a1*.5642*X**-.5, a1*.2233*X**-.75, a1*.1210*X**-1.
    return L1**(2/b-1)*L2**(2-2/b) if b<=2 else (L2**(2/b)*Li**(1-2/b) if b<np.inf else Li)
def doma(b,X):
    L1,Li=a1*.4839*X**-1., a1*.1410*X**-1.5
    return L1**(1/b)*Li**(1-1/b) if b<np.inf else Li
va_inf=lambda X:oma(np.inf,X)
def Flin(name,b,X,deriv=0):
    Va,V,dV={'P':(ua_inf,uinf,udr),'Q':(va_inf,vinf,vdr)}[name]
    dVa_inf=oma(np.inf,X) if name=='P' else doma(np.inf,X)   # ∂y u_a = ω_a ; ∂y v_a = ∂y ω_a
    if deriv==0: return Va(X)*om(b,X)+V(X)*oma(b,X)
    c=1/(1/b-1/r) if 1/b>1/r else None
    t=Va(X)*dom(b,X)+dVa_inf*om(b,X)+V(X)*doma(b,X)
    return t+(dV(X)*oma(c,X) if c else np.inf)
F=Flin
C=[('w 2,3/4','w',2,.75,0),('w dy,inf,3/2','w',np.inf,1.5,1),('w dy,1,1','w',1,1.,1),
   ('u inf,1/2','u',np.inf,.5,0),('u q','u',q,.5-1/q,0),('u dy,r','u',r,1-1/(2*r)-eta,1),
   ('v inf,1-phi','v',np.inf,1-phi,0),('v p','v',p,1-phi-1/p,0),('v dy,r','v',r,1.5-1/(2*r)-xi,1)]
TERMS={'w':[('K2','Q'),('K6','P')],'u':[('K8','Q'),('P','Q'),('K2','P')],'v':[('Qc','Q'),('K2','Q'),('K6','P')]}
def Nlin(x0):
    xs=x0*np.concatenate([1+np.logspace(-6,0,25),np.logspace(math.log10(2.01),5,40)]); rows={}
    for lab,fld,s,sig,dv in C:
        rows[lab]=max(math.sqrt(1+x*x)**sig*sum(J1(k,f,s,x,x0,dv) for k,f in TERMS[fld]) for x in xs)
    return sum(rows.values()),rows
for x0 in [1e10,1e12,1e13,1e14]:
    tot,rows=Nlin(x0); top=sorted(rows.items(),key=lambda kv:-kv[1])[:3]
    print(f'x0={x0:.0e} ({x0/30:.1e} radii)  N_lin={tot:.3g}   top: '+', '.join(f'{k} {v:.2g}' for k,v in top))
# residual |||N(U_a)||| (both factors U_a): P = u_a ω_a, Q = v_a ω_a
def Fres(name,b,X,deriv=0):
    Va={'P':ua_inf,'Q':va_inf}[name]
    if deriv==0: return Va(X)*oma(b,X)
    dVa=oma(np.inf,X) if name=='P' else doma(np.inf,X)
    return Va(X)*doma(b,X)+dVa*oma(b,X)
