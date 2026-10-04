# 54 §3-4 (C1, C2, C6, C7): energy-tail sizing with (1-xi^2)^3 bubbles, q2 = (Gsym/L2^2 + Gfull/(L1 L2))/nu,
# the Stokes-pressure wall terms (54 §2.3, etail_gamma.py), Schur rule Lam_th >= dUth/(1.6 nu), and ONE resolution
# rule applied to BOTH routes (C7).  FLOAT, INDICATIVE: local sups are 37/47 ASSUMED round values (not x-bar).  < 5 s.
import numpy as np, json
from scipy.optimize import brentq
nu=2/65; Om=0.42; KGP=287
F0,F1,F2a,F2b=2.0700,2.8646,7.854,3.980          # 42 (COMPUTED-RIGOROUS)
C0g,Coscg=1.6,0.5
edges=[1,1.5,2.5,4]+list(range(12,101,8))
RFULL=2.0                                          # ASSUMED G_full/G_sym (referee C2: shear => 2); P10-2 must measure
def sups(r):
    if r<=1.5: s=dict(G=5.0,C0=0.5,Cosc=0.10,Gsym=5.5,dUth=0.5)
    elif r<=4: s=dict(G=1.0,C0=1.4,Cosc=0.40,Gsym=2.5,dUth=1.5)
    elif r<=30:s=dict(G=0.2,C0=1.0,Cosc=0.30,Gsym=0.6,dUth=1.2)
    else:      s=dict(G=0.02,C0=1.0,Cosc=0.10,Gsym=0.07,dUth=1.0)
    s['Gfull']=RFULL*s['Gsym']; return s
def qsup(L,s,rho):
    p=s['C0']/(nu*L); f2=F2a+p*F2b; w=1+1.5*rho
    return (s['G']*w*f2+(2*C0g+Coscg)*(1/rho+1.5)*f2)/(nu*L*L)+s['Cosc']*(F1+1.5*f2/L)/(nu*L)
def lam_sup(s,qt):
    best=np.inf
    for rho in np.geomspace(0.3,40,60):
        g=lambda L: qsup(L,s,rho)-qt
        if g(1e5)<0: best=min(best,brentq(g,1e-2,1e5))
    return best
def lam_sup_ll(s,q):
    g=lambda L: s['Cosc']*(F1+1.5*(F2a+s['C0']/(nu*L)*F2b)/L)/(nu*L)-q; Lo=brentq(g,1e-2,1e5)
    gm=lambda L: s['G']*(F2a+s['C0']/(nu*L)*F2b)/(nu*L*L)-0.15; return max(Lo,brentq(gm,1e-3,1e5))
# ---- the two resolution rules (C7): each applied to BOTH routes
def res_poinc(L,a,b):     # U1: tail Poincare >= L.  (3,3)-bubble PROVED form (etail_poinc.py / doc 61):
    h=(b-a)/2; t2=(L*h)**2*b/a                     #   Lam1 >= sqrt((a/b) n0(n0+1))/h ; core degree N_e = n0+5
    n0=np.ceil((-1+np.sqrt(1+4*t2))/2); return n0+5, np.ceil(L*b)   # angular: velocity Poincare (m-1)/r_b >= L -> M = L r_b
def res_band(L,a,b):      # U2: 37 band rule (tol 1e-12): 1.2 L per unit length, M = 2.44 L r
    return np.ceil(1.2*L*(b-a)), np.ceil(2.44*L*b)
def lam_energy(s,q):      # C2: (Gsym+Gfull)/(nu L^2) <= q  (L1=L2=L)
    return np.sqrt((s['Gsym']+s['Gfull'])/(nu*q))
def block(route,q,rule,schur=None):
    N=[];P=[];L=[];Lth=[]
    for a,b in zip(edges[:-1],edges[1:]):
        s=sups(b)
        if route=='sup_ll': Lm=lam_sup_ll(s,q)
        elif route=='sup':  Lm=lam_sup(s,q)
        else:               Lm=lam_energy(s,q)
        La=Lm if schur is None else max(Lm,s['dUth']/(schur*nu))
        n_r,_=rule(Lm,a,b); _,M=rule(La,a,b)
        N.append(n_r); P.append(2*M+1); L.append(Lm); Lth.append(La)
    return np.array(N),np.array(P),np.array(L),np.array(Lth)
def cost(N,P,xN=250,xP=351):
    N=np.maximum(N,xN/len(N)); P=np.maximum(P,xP)
    Nx=N.sum(); Np=P.max(); n=4*Nx*Np; n_var=4*(N*P).sum()
    ne=2e4; hfine=(n_var/ne)*(ne/3.8e4)**3+(n_var/ne)*(4*Np/3.8e4)**3
    return dict(Nx=int(Nx),Np=int(Np),n=n,n_var=n_var,h_fine=hfine)
out={}
print(f"nu={nu:.5f}; G_full/G_sym={RFULL} (ASSUMED); elements {edges}")
for rname,rule in [('U1_poinc',res_poinc),('U2_band',res_band)]:
    print(f"\n==== resolution rule {rname} (applied to BOTH routes) ====")
    for tag,route,q,sch in [('sup_ll_0.25','sup_ll',0.25,None),('sup_0.25','sup',0.25,None),('sup_0.07','sup',0.07,None),
                            ('E_sect_0.3','E',0.3,None),('E_sect_0.15','E',0.15,None),('E_ring_0.3','E',0.3,1.6),('E_ring_0.3_old2','E',0.3,2.0)]:
        N,P,L,Lth=block(route,q,rule,sch); c=cost(N,P)
        idx=[0,1,3,14]
        print(f"[{tag:15s}] Lam(wall,1.5-2.5,4-12,far)="+"/".join(f"{L[i]:.0f}" for i in idx)
              +(" Lam_th="+"/".join(f"{Lth[i]:.0f}" for i in idx) if sch else "")
              +f"  Nx={c['Nx']} Np={c['Np']} n={c['n']:.3g} (ring-var {c['n_var']:.3g}) fine-el h/harm={c['h_fine']:.3g}")
        out[f"{rname}:{tag}"]=dict(Lam=L.tolist(),Lam_th=Lth.tolist(),N_e=N.tolist(),Np_e=P.tolist(),**c)
    e=out[f"{rname}:E_ring_0.3"]['n_var']; es=out[f"{rname}:E_sect_0.3"]['n_var']
    for t in ['sup_ll_0.25','sup_0.25','sup_0.07']:
        print(f"   n ratio (ring-var) {t}/E_sect = {out[f'{rname}:{t}']['n_var']/es:.3g},  {t}/E_ring = {out[f'{rname}:{t}']['n_var']/e:.3g}")
# ---- per-element coercivity of the tail at the E_sect_0.3 / U1 sizing (C1 incl. far element, C2, wall pressure terms)
import etail_gamma as eg
d=out['U1_poinc:E_sect_0.3']; Lw=d['Lam'][0]; Mw=int(np.ceil(Lw*1.5))
g2,beta,leak=eg.gamma2(Mw+1); g=np.sqrt(g2)
print(f"\n==== per-element tail coercivity (U1, E_sect, q*=0.3) ====\n wall angular cut M_w={Mw}: gamma^2={g2:.4f} (closed form (M+1)/(3M-1)={(Mw+1)/(3*Mw-1):.4f}), beta={beta:.4f}, leak(r>1.5)={leak:.2e}")
print(" element     Gsym  Gfull   Lam   Q_e=(Gsym+Gfull)/(nu Lam^2)   old 47 q=2Gsym/(nu Lam^2)")
Qs=[]
for i,(a,b) in enumerate(zip(edges[:-1],edges[1:])):
    s=sups(b); L=d['Lam'][i]; Q=(s['Gsym']+s['Gfull'])/(nu*L*L); Qs.append(Q)
    print(f" [{a:5.1f},{b:5.1f}] {s['Gsym']:5.2f} {s['Gfull']:5.2f} {L:6.2f}   {Q:.4f}                        {2*s['Gsym']/(nu*L*L):.4f}")
sw=sups(1.5); Gmaxfar=max(sups(b)['Gfull'] for b in edges[2:])
qpi=g*sw['Gfull']*(beta/Lw+1/Lw**2)/nu + g*leak*Gmaxfar/(nu*min(d['Lam'][1:])**2)
Qtot=max(Qs)+qpi; kap=1-g2-Qtot
print(f" wall pressure terms q_pi = gamma*Gfull_w*(beta/Lam_w + 1/Lam_w^2)/nu + leak = {qpi:.4f}")
print(f" coercivity: Re b(u,u) >= nu*(1 - gamma^2 - Q)||Du||^2,  1-gamma^2-Q = 1-{g2:.4f}-{Qtot:.4f} = {kap:.4f}")
print(f" ||T||_(Y_T->T) <= 1/(nu*{kap:.4f}) = {1/(nu*kap):.2f}   (47: 1/(nu*0.7) = {1/(nu*0.7):.2f})")
# HEADLINE sizing (C7 single rule, energy): same relative margin as 47:  Q_max + q_pi <= 0.3(1-gamma^2)
# (=> ||T|| <= 1/(0.7 nu (1-gamma^2))).  Budget split t1 (all elements, Q_e<=t1) / t2 (wall pressure terms q_pi<=t2), optimised.
Tt=0.3*(1-g2); best=None
def qpi_of(L):
    m=int(np.ceil(L*1.5))+1; gg2=m/(3*m-4); bb=np.sqrt(2/((2*m-1)*(2*m-2))); gg=np.sqrt(gg2)   # closed forms, = etail_gamma.log to 6 digits for m>=10
    return gg*sw['Gfull']*(bb/L+1/L**2)/nu, gg2
for sfrac in np.linspace(0.5,0.995,34):
    t1=sfrac*Tt; t2=Tt-t1
    N=[];P=[];L=[]
    for i,(a,b) in enumerate(zip(edges[:-1],edges[1:])):
        s_=sups(b); Lm=lam_energy(s_,t1)
        if i==0: Lm=max(Lm,brentq(lambda X: qpi_of(X)[0]-t2,5,1e4))
        n_r,M=res_poinc(Lm,a,b); N.append(n_r); P.append(2*M+1); L.append(Lm)
    c=cost(np.array(N),np.array(P))
    if best is None or c['n_var']<best[1]['n_var']: best=(sfrac,c,L,N,P)
sfrac,c,L,N,P=best; qp,gg2=qpi_of(L[0])
print(f"\n==== HEADLINE (U1, sectors): Q_max+q_pi <= 0.3(1-gamma^2) = {Tt:.4f}; best split t1={sfrac*Tt:.4f}, t2={Tt-sfrac*Tt:.4f}")
print(f" Lam per element: "+" ".join(f"{x:.1f}" for x in L))
print(f" wall: Lam_w={L[0]:.1f}, M_w={int(np.ceil(L[0]*1.5))}, gamma^2={gg2:.4f}, q_pi={qp:.4f};  far element Lam={L[-1]:.2f}, Q_far={sfrac*Tt:.4f}")
print(f" Nx={c['Nx']} Np={c['Np']} n={c['n']:.3g} (ring-var {c['n_var']:.3g}) fine-el h/harm={c['h_fine']:.3g};  ||T|| <= 1/(nu*{0.7*(1-gg2):.4f}) = {1/(nu*0.7*(1-gg2)):.2f}")
# ring-Fourier with the C6 Schur rule on top of the headline radial sizing
P2=[]
for i,(a,b) in enumerate(zip(edges[:-1],edges[1:])):
    s_=sups(b); _,M=res_poinc(max(L[i],s_['dUth']/(1.6*nu)),a,b); P2.append(2*M+1)
c2=cost(np.array(N),np.array(P2))
print(f" ring-Fourier + Schur (Lam_th>=dU/(1.6nu)): Np={c2['Np']} n={c2['n']:.3g} (ring-var {c2['n_var']:.3g}) fine-el h/harm={c2['h_fine']:.3g}")
P3=[]
for i,(a,b) in enumerate(zip(edges[:-1],edges[1:])):
    s_=sups(b); _,M=res_poinc(max(L[i],s_['dUth']/(1.05*nu)),a,b); P3.append(2*M+1)
c3=cost(np.array(N),np.array(P3))
print(f" ring-Fourier + Schur transferred with the 2-D ||T|| (Lam_th>=dU/(1.05nu), etail_schur.log): Np={c3['Np']} n={c3['n']:.3g} (ring-var {c3['n_var']:.3g}) fine-el h/harm={c3['h_fine']:.3g}")
for t in ['sup_ll_0.25','sup_0.25','sup_0.07']:
    print(f"   n ratio (ring-var, U1) {t}/HEADLINE-ring(1.05) = {out['U1_poinc:'+t]['n_var']/c3['n_var']:.3g}")
for t in ['sup_ll_0.25','sup_0.25','sup_0.07']:
    print(f"   n ratio (ring-var, U1) {t}/HEADLINE-sect = {out['U1_poinc:'+t]['n_var']/c['n_var']:.3g}, /HEADLINE-ring = {out['U1_poinc:'+t]['n_var']/c2['n_var']:.3g}")
out['coerc']=dict(Mw=Mw,gamma2=g2,beta=beta,leak=leak,Q=Qs,q_pi=qpi,kappa=kap,Tnorm=1/(nu*kap),Lam_far=d['Lam'][-1])
out['headline']=dict(t1=sfrac*Tt,t2=Tt-sfrac*Tt,Lam=list(map(float,L)),gamma2=gg2,q_pi=qp,Tnorm=1/(nu*0.7*(1-gg2)),**c,ring=c2)
json.dump(out,open('etail_sizes.json','w'),indent=1)
