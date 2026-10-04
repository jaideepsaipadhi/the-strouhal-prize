# D1 (47): required tail resolution Lambda and certified-block sizes/costs, SUP route (42 rigorous constants)
# vs ENERGY route (47 §2-3). FLOAT, INDICATIVE: local sups are 37's ASSUMED round values, not x-bar.  <5 s.
import numpy as np, json, sys
from scipy.optimize import brentq
nu=2/65; Om=0.42; KGP=287
F0,F1,F2a,F2b=2.0700,2.8646,7.854,3.980          # 42 §0 #2 (COMPUTED-RIGOROUS, uniform in p,s)
C0g,Coscg=1.6,0.5                                  # global sups (42 §3.6, ASSUMED)
# radial elements (33 a1): walls [1,1.5,2.5,4] then 8-unit elements to 100 -> 15 elements
edges=[1,1.5,2.5,4]+list(range(12,101,8))
# ring-max local sups (ASSUMED; 37 §4/§6).  G (mean grad), C0 (|U|), Cosc (osc sup), Gtot (sup |sym grad U(x,t)|)
def sups(r):
    if r<=1.5: return dict(G=5.0,C0=0.5,Cosc=0.10,Gtot=5.5)
    if r<=4:   return dict(G=1.0,C0=1.4,Cosc=0.40,Gtot=2.5)
    if r<=30:  return dict(G=0.2,C0=1.0,Cosc=0.30,Gtot=0.6)
    return dict(G=0.02,C0=1.0,Cosc=0.10,Gtot=0.07)
def qsup(L,s,rho):                                  # 42 §3.1, localised sup-W row
    p=s['C0']/(nu*L); f2=F2a+p*F2b; w=1+1.5*rho
    return (s['G']*w*f2+(2*C0g+Coscg)*(1/rho+1.5)*f2)/(nu*L*L)+s['Cosc']*(F1+1.5*f2/L)/(nu*L)
def lam_sup(s,qt):
    best=np.inf
    for rho in np.geomspace(0.3,40,60):
        g=lambda L: qsup(L,s,rho)-qt
        if g(1e5)<0: best=min(best,brentq(g,1e-2,1e5))
    return best
cN,cM=1.2,2.44                                      # 37 §3 band-resolution rules (tol 1e-12)
def block(route,q):
    N=[];P=[];L=[]
    for a,b in zip(edges[:-1],edges[1:]):
        s=sups(b); h=(b-a)/2
        if route=='sup_ll':   # 37-style like-for-like: osc term alone <= q (rigorous F1^w), mean term <= 0.15, no outer charge
            g=lambda L: s['Cosc']*(F1+1.5*(F2a+s['C0']/(nu*L)*F2b)/L)/(nu*L)-q
            Lo=brentq(g,1e-2,1e5); gm=lambda L: s['G']*(F2a+s['C0']/(nu*L)*F2b)/(nu*L*L)-0.15
            Lm=max(Lo,brentq(gm,1e-3,1e5)); n_r=cN*Lm*(b-a); M=cM*Lm*b
        elif route=='sup':
            Lm=lam_sup(s,q); n_r=cN*Lm*(b-a); M=cM*Lm*b
        elif route=='energyS':                         # energy + Schur gluing with ring-global Fourier in theta (47 §5.3):
            # angular coefficient u_theta has O(1) zero-mean variation dUth around every ring -> need dUth/(nu Lam_th) <= 2
            dUth=0.5 if b<=1.5 else (1.5 if b<=4 else (1.2 if b<=30 else 1.0))   # ASSUMED
            Lm=np.sqrt(2*s['Gtot']/(nu*q)); Lth=max(Lm,dUth/(2*nu))
            t=Lm*h*np.sqrt(b/a); n_r=max(np.ceil((-3+np.sqrt(1+4*t*t))/2),1); M=Lth*b-1; Lm=Lth
        else:                                         # energy, velocity H^2 tail: Lam^2 >= 2 Gtot/(nu q)  (47 §2.3)
            Lm=np.sqrt(2*s['Gtot']/(nu*q))
            # Legendre-bubble Jackson on the element, r-weight ratio sqrt(b/a): sqrt((N+1)(N+2)) >= Lam*h*sqrt(b/a)
            t=Lm*h*np.sqrt(b/a); n_r=max(np.ceil((-3+np.sqrt(1+4*t*t))/2),1)
            M=Lm*b-1
        N.append(n_r); P.append(2*np.ceil(M)+1); L.append(Lm)
    return np.array(N),np.array(P),np.array(L)
def cost(N,P,xN=250,xP=351):
    # x-bar basis floor (33 target): N_tot>=250 spread over elements, Np>=351
    N=np.maximum(N,xN/len(N)); P=np.maximum(P,xP)
    Nx=N.sum(); Np=P.max(); n=4*Nx*Np                 # tensor block (brief's model n=4 Nx Np)
    n_var=4*(N*P).sum()                               # ring-variable Np
    hrs=(n/3.8e4)**3; hrs_var=(n_var/3.8e4)**3        # certinv dense: ~1 h/harmonic at n=3.8e4, n^3
    # element static condensation (33 c): per element (4 N_e Np_e)^3 + interface Schur (4 Np)^3, same flop rate
    hsc=sum((4*a*b/3.8e4)**3 for a,b in zip(N,P))+len(N)*(4*Np/3.8e4)**3
    ne=2e4; hfine=(n_var/ne)*(ne/3.8e4)**3+ (n_var/ne)*(4*Np/3.8e4)**3   # fine elements, n_e<=2e4 each, + interface Schurs
    return dict(Nx=int(Nx),Np=int(Np),n=n,n_var=n_var,h=hrs,h_var=hrs_var,h_sc=hsc,h_fine=hfine)
out={}
print(f"nu={nu:.5f} Omega={Om} K_GP={KGP}; elements {edges}")
for route,qs in [('sup_ll',[0.25]),('sup',[0.25,0.07]),('energy',[0.3,0.15]),('energyS',[0.3])]:
    for q in qs:
        N,P,L=block(route,q); c=cost(N,P)
        if route.startswith('sup'):   # k-dependence (37 §4 heuristic): Lam_k^2 = Lam_0^2 - Omega k/nu, floored by x-bar basis
            tot=0;tsc=0;tf=0
            for k in range(KGP):
                Lk=np.sqrt(np.maximum(L**2-Om*k/nu,0)); f=np.where(L>0,Lk/L,0)
                ck=cost(N*f,P*f); tot+=ck['h']; tsc+=ck['h_sc']; tf+=ck['h_fine']
        else: tot=c['h']*KGP; tsc=c['h_sc']*KGP; tf=c['h_fine']*KGP
        print(f"\n[{route} q*={q}] Lambda per element: "+" ".join(f"{x:.0f}" for x in L))
        print(f"  N_e: "+" ".join(f"{x:.0f}" for x in N)+f"\n  Np_e: "+" ".join(f"{x:.0f}" for x in P))
        print(f"  Nx={c['Nx']} Np={c['Np']} n=4NxNp={c['n']:.3g} (ring-var {c['n_var']:.3g}); dense h/harm(k=0)={c['h']:.3g} "
              f"(ring-var {c['h_var']:.3g}); static-cond h/harm={c['h_sc']:.3g}")
        print(f"  total over k<{KGP}: dense {tot:.3g} h, static-cond {tsc:.3g} h, fine-element {tf:.3g} h (k=0: {c['h_fine']:.3g} h); dense mem ~{1.93e-8*c['n']**2:.3g} GB")
        out[f"{route}_{q}"]=dict(Lam=L.tolist(),N_e=N.tolist(),Np_e=P.tolist(),**c,total_dense_h=tot,total_sc_h=tsc,total_fine_h=tf)
base=cost(np.zeros(15),np.zeros(15)); print(f"\n[x-bar floor only] n={base['n']:.3g} dense h/harm={base['h']:.3g} static-cond {base['h_sc']:.3g} fine {base['h_fine']:.3g}")
json.dump(out,open('d1_sizes.json','w'),indent=1)
