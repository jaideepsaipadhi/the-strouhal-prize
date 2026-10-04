# 119: uniform high-k bound for the core->ext ring commutator a_k (float; inputs = proxy sups, labelled)
import math
Om=0.436271; nu=2/65
Cbar=1.2; Gs=12.0; Gam=12.0; Gbar=12.0    # D2 sups (proxy, conservative: Gam<=Gbar)
U1=1.05; G1=0.02                           # sups on S1 (far field, 85/108 proxy point)
def rho(k,s,eps0=0.999,eps1=0.5):
    S0=Gs+s*Gam+s*s*Cbar**2/(4*eps0*nu); S1=Gs+s*Gam+s*s*Cbar**2/(4*eps1*nu)
    m0=s*k*Om-S0; m1=s*k*Om-S1
    if m0<=0 or m1<=0: return None
    return math.sqrt(1+s*s)/m0, math.sqrt(1+s*s)/(2*math.sqrt((1-eps1)*nu*m1))
def a_bound(k,ell,gap,cA,rhoc):
    P=max(1,ell/math.pi); c1=1.5/ell; c2=4.0/ell**2   # smoothstep in log r: sup r|chi'|=1.5/l, r^2|chi''|<=(6/l^2+1.5/l)
    best=None
    for i in range(1,4000):
        s=i*0.01; r=rho(k,s)
        if r is None: continue
        r0,r1=r
        cu=(2*U1*c1+nu*(c2+c1)*3)/rhoc      # |chi'|,|lap chi| ~ /rho_c
        cg=(2+math.sqrt(2))*nu*c1/rhoc
        psi=c1*P*(k*Om*r0 + (U1*(c2+c1)+G1*c1+nu*8/ell**3)/rhoc*r0)
        nuAu=1+k*Om*r0+Cbar*r1+Gbar*r0
        pres=c1*P*(math.exp(-gap)+Cbar*r1+Gbar*r0+math.sqrt(max(cA**2-1,0))*nuAu)
        tot=cu*r0+cg*r1+psi+pres
        if best is None or tot<best[0]: best=(tot,s,psi,pres,r0,r1)
    return best
for (ell,gap,lab) in [(1.24,1.24,'equal(20,1e4)'),(1.86,0.93,'wide(20,1e4)'),(math.pi,1.5,'l=pi')]:
    print('layout',lab)
    for cA in [1.0,5.26]:
        for k in [30,60,87,120,200,400,1000,1e4]:
            b=a_bound(k,ell,gap,cA,1000.0)
            if b: print(f"  cA={cA} k={k:>6}: a<= {b[0]:.3f} (psi {b[2]:.3f}, pres {b[3]:.3f}) s={b[1]:.2f} rho0={b[4]:.2e} rho1={b[5]:.2e}")
    P=max(1,ell/math.pi); print(f"  floor limits: psi->(1.5/l)P={1.5/ell*P:.3f}; pres(cA=1)->(1.5/l)P(e^-g)={1.5/ell*P*math.exp(-gap):.3f}")
