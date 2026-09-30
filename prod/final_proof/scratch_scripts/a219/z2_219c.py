# 219: Z2_par with (b) core-trace C_T~^w, (a) two-phase weight switch, (c) R0 in {200,250,300,400}. arb. env PPL_NU/PPL_D; argv: R0 list
import sys; sys.path.insert(0,'.')
import r8c_trace as M
from flint import arb
up=M.up
def setR0(R0):
    M.R0=arb(R0); M.qx=M.nu/(2*M.R0); M.e0=M.Acoef/M.R0.sqrt()
def mu(e,g,Tb,Cb): return e*(Tb/2+1)/(1-e*Tb)-(1-e*Cb/(1-e*Cb))*g
def norm(lam0,R0,emax=57,M_=4000):
    s=arb(0); h=arb(emax-6)/M_; f=lambda e:4*R0*M.nu*e**(3+4*lam0)/(1+M.nu*e*e/2)**2
    for i in range(M_):
        a=6+h*i; fa=f(a); fb=f(a+h); s+=(fa if fa.upper()>fb.upper() else fb)*h
    return s.sqrt()
def run(phases,T=120,N=6000):
    """phases: list of (t_start, g, Tb, Cb, s) ; y'<=mu y + s, left-endpoint freezing (mu decreasing in t on each phase, s const)."""
    e0=M.e0; h=arb(T)/N; y=arb(0); best=arb(0); Tmax=max(p[2] for p in phases)
    for i in range(N):
        t=h*i; ph=[p for p in phases if p[0]<=float(t.mid())][-1]
        _,g,Tb,Cb,s=ph; e=e0*(-t/2).exp(); assert (e*Cb).upper()<0.5, 'threshold'
        m=mu(e,g,Tb,Cb); y=y*(m*h).exp()+s*((m*h).exp()-1)/m; y=arb(y.upper())
        if y.upper()>best.upper(): best=y
    _,g,Tb,Cb,s=phases[-1]; mT=mu(e0*(-arb(T)/2).exp(),g,Tb,Cb); assert mT.upper()<0
    tail=s/(-mT); best=best if best.upper()>tail.upper() else tail
    return best/(1-e0*Tmax)
cache={}
def cst(l,R):
    if (l,R) not in cache:
        o=M.config(l,R); cache[(l,R)]=(o['g'],o['TbW'],o['CTW'])
    return cache[(l,R)]
import os; LAMS=os.environ.get('LAMS','0.12 0.15 0.20').split(); RS=[float(x) for x in os.environ.get('RS','7').split()]
R0s=[int(a) for a in sys.argv[1:]] or [200]
for R0 in R0s:
    setR0(R0); cache.clear(); e0=M.e0
    print('=== R0 %d  eps0 %.6f'%(R0,up(e0)),flush=True)
    best=None
    for l in LAMS:
        for R in RS:
            g,Tb,Cb=cst(l,R); n=norm(arb(l),arb(R0))
            ok=(e0*Cb).upper()<0.5
            if ok:
                G=run([(0,g,Tb,Cb,arb(1))]); Z=2*G*n/arb(R0).sqrt()
                print(' single  lam0 %s R %s g %.5f C_T %.4f e0C %.4f Gamma %.3f norm %.1f Z2par %.0f'%(l,R,up(g),up(Cb),up(e0*Cb),up(G),up(n),up(Z)),flush=True)
                if best is None or up(Z)<best[0]: best=(up(Z),'single %s R%s'%(l,R))
            else:
                # (a) two phases: weight la (admissible) on [0,t1], then l from t1 (same core R => w_l <= w_la, norms monotone)
                t1=float((2*((2*e0*Cb).log())).upper())+0.02
                for la in ('0.10','0.15','0.20','0.30','0.37'):
                    ga,Ta,Ca=cst(la,R)
                    if not (e0*Ca).upper()<0.5 or float(la)<=float(l): continue
                    na=norm(arb(la),arb(R0))
                    G=run([(0,ga,Ta,Ca,na),(t1,g,Tb,Cb,n)]); Z=2*G/arb(R0).sqrt()
                    print(' 2-phase lam0 %s<-%s R %s t1 %.3f C_T %.4f/%.4f Gamma*s %.1f Z2par %.0f'%(l,la,R,t1,up(Cb),up(Ca),up(G),up(Z)),flush=True)
                    if best is None or up(Z)<best[0]: best=(up(Z),'2phase %s<-%s R%s'%(l,la,R))
    Z=best[0]; print('BEST R0 %d: Z2par %.0f (%s)  Z2=+23 -> Y(DtN b260) %.3e(1-Z1)^2(1-eta)  Y(b69) %.3e(1-Z1)^2'%(R0,Z,best[1],1/(4*(Z+23)*260),1/(4*(Z+23)*69)),flush=True)
