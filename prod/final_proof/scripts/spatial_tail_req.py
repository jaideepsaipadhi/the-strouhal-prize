# 37 §4: required local Lambda and implied mode counts (FLOAT, INDICATIVE; local sups are ASSUMED, not x-bar).
import numpy as np
from scipy.optimize import brentq
nu=2/65; Om=0.437
F1=2.25                         # sup_{p,s} f1 (37 §2 table)
f2=lambda p: 5.1+0.95*p         # INDICATIVE fit/majorant of f2 (37 §2 table, p<=16)
def lam_req(G,V,Co,qm=0.15,qo=0.25):
    Lo=F1*Co/(nu*qo)
    Lm=brentq(lambda L: G*f2(V/(nu*L))/(nu*L*L)-qm,1e-3,1e5) if G>0 else 0
    return max(Lo,Lm),Lo,Lm
regions=[("wall layer",1.0,1.5,5.0,0.5,0.10,2*np.pi),
         ("near body/wake",1.5,4.0,1.0,1.4,0.40,2*np.pi),
         ("street sector",4.0,30.0,0.2,1.0,0.30,None),
         ("far-wake sector",30.0,100.0,0.02,1.0,0.10,None),
         ("outside wake",4.0,100.0,0.005,1.0,0.02,None)]
cN=1.2  # radial modes per unit length per unit Lambda (N/(2a) ~ 1.1-1.22 Lambda, tol 1e-12, X>=50)
cM=2.44 # angular |m|<=M with M = cM*Lambda*r
print("# region            r-range      G    |U|  Cosc | Lam  (osc,mean) | radial modes   angular modes at r_max")
for name,r0,r1,G,V,Co,ang in regions:
    L,Lo,Lm=lam_req(G,V,Co)
    nrad=cN*L*(r1-r0)
    if name=="street sector": width=lambda r: 2*max(0.6*4/r,0.15)   # rad, ASSUMED wake sector
    elif name=="far-wake sector": width=lambda r: 0.2
    elif name=="outside wake": width=lambda r: 2*np.pi
    else: width=lambda r: 2*np.pi
    Mtot=(1/np.pi)*cM*L*r1*width(r1)
    print(f"{name:18s} [{r0:5.1f},{r1:5.1f}] {G:5.3f} {V:4.1f} {Co:4.2f} | {L:6.1f} ({Lo:5.1f},{Lm:5.1f}) | {nrad:9.0f}   {Mtot:9.0f}")
print("# k-dependence (heuristic): Lam_k^2 ~ Lam_0^2 - Omega k/nu; Omega/nu =",round(Om/nu,1))
for L0 in [20,50,80,120]:
    print("  Lam_0=%4d : Lam_k=0 at k >= %d"%(L0,int(np.ceil(L0**2*nu/Om))))

# ---- energy (space-time L^2, velocity form) route, 37 §6: Lam_P^2 >= G_tot/(nu q), G_tot = sup|sym grad U(x,t)| (ASSUMED)
print("# ENERGY route: region  G_tot  Lam_P  radial N per element (a=half-length)   angular M at r_max (uniform theta)")
q=0.3
for name,r0,r1,Gt,a in [("wall layer",1,1.5,5.5,0.25),("near body/wake",1.5,4,2.5,0.75),("street",4,30,0.6,4.0),("far wake",30,100,0.07,4.0),("outside wake",4,100,0.01,4.0)]:
    Lp=np.sqrt(Gt/(nu*q)); print(f"  {name:16s} {Gt:5.2f} {Lp:6.1f}   N >= {Lp*a:6.0f}   M >= {Lp*r1:6.0f}")
