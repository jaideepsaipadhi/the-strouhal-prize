# 212 §3: Z2_par with f2's OWN polynomial-weight constants (agrp_r8c config(lam0,R) = weight |eta|^{3+4 lam0}):
# ||T~||_w, C_T~^w and the certified gap g (< lam0, commutator-corrected). Exact Gronwall as a205/z2arb.py (arb). rho = 0.
from flint import arb, ctx
ctx.prec=100
nu=arb(2)/65; D=arb("1.3635"); R0=arb(200)
A=D/(4*arb.pi()*nu).sqrt(); e0=A/R0.sqrt()
def up(x): return float(arb(x.upper()).mid())
def Gam(g,Tb,Cb,T=120,N=6000):
    mu=lambda t:(lambda e:e*(Tb/2+1)/(1-e*Tb)-(1-e*Cb/(1-e*Cb))*g)(e0*(-t/2).exp())
    assert (e0*Cb).upper()<1
    h=arb(T)/N; y=arb(0); best=arb(0)
    for i in range(N):
        m=mu(h*i); y=y*(m*h).exp()+((m*h).exp()-1)/m; y=arb(y.upper())
        if y.upper()>best.upper(): best=y
    mT=mu(arb(T)); assert mT.upper()<0
    tail=1/(-mT); best=best if best.upper()>tail.upper() else tail
    return best/(1-e0*Tb)
def norm(lam0,emax=57,M=4000):
    s=arb(0); h=arb(emax-6)/M; f=lambda e:4*R0*nu*e**(3+4*lam0)/(1+nu*e*e/2)**2
    for i in range(M):
        a=6+h*i; fa=f(a); fb=f(a+h); s+=(fa if fa.upper()>fb.upper() else fb)*h
    return s.sqrt()
rows=[('0.10','6','0.09003','1.675864','5.34842'),('0.15','7','0.13643','1.675141','4.10385'),('0.15','6.5','0.13916','1.675268','4.19591'),
      ('0.20','7','0.18643','1.675139','3.79603'),('0.20','8','0.17784','1.675110','3.95726'),('0.25','7','0.23642','1.675136','3.57537'),
      ('0.30','7','0.28642','1.675135','3.40575'),('0.35','7','0.33642','1.675133','3.26930'),('0.37','6.8','0.35767','1.675154','3.21606'),('0.38','6.8','0.36767','1.675154','3.19312'),('0.40','7','0.38642','1.675132','3.15597'),('0.50','7','0.48642','1.675129','2.97611'),
      ('0.15 (205: w-values, nominal gap)','-','0.15','1.6754','2.6629')]
print('e0 C_T threshold (<1/2 for k<1 at tau0):')
for lam0,R,g,Tb,Cb in rows:
    l=arb(lam0.split()[0]); G=Gam(arb(g),arb(Tb),arb(Cb)); n=norm(l); Z=2*G*n/R0.sqrt()
    print('lam0 %-34s R %-3s g %.5f  ||T~||_w %.4f C_T~^w %.4f e0C_T %.3f | Gamma %.3f norm %.1f Z2par %.0f | Y(b69,Z1=0) %.3e Y(DtN b260) %.3e(1-eta)'%(
        lam0,R,float(g),float(Tb),float(Cb),up(e0*arb(Cb)),up(G),up(n),up(Z),1/(4*(up(Z)+23)*69),1/(4*(up(Z)+23)*260)))
