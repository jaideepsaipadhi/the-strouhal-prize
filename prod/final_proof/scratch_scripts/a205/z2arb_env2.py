# arb: Z2_par with the exact-Gronwall Gamma (replaces Gg's e^I*[2ln+1/de] bound).  rho = source decay rate (0 = present X rows).
# y' <= mu(t) y + e^{-rho t}, y(0)=0, mu decreasing -> frozen left-end values are upper bounds; tail: y <= max(y(T), e^{-rho T}/|mu(T)|).
from flint import arb, ctx
import sys
ctx.prec=100
import os
nu=arb(os.environ.get("NU","0.04")); D=arb(os.environ.get("DD","1.40")); R0=arb(os.environ.get("R0","200")); Tb=arb(os.environ.get('TB','1.6754')); Cb=arb(os.environ.get('CB','2.6629'))
A=D/(4*arb.pi()*nu).sqrt(); e0=A/R0.sqrt()
def mu(t,g):
    e=e0*(-t/2).exp(); k=e*Cb/(1-e*Cb); cc=(Tb/2+1)/(1-e*Tb); return e*cc-(1-k)*g
def up(x): return float(arb(x.upper()).mid()) if hasattr(x,'upper') else x
def Gam(g,rho,T=120,N=6000):
    h=arb(T)/N; y=arb(0); best=arb(0)
    for i in range(N):
        t=h*i; m=mu(t,g); s=(-rho*t).exp()
        y=y*(m*h).exp()+s*(((m*h).exp()-1)/m)
        y=arb(y.upper()); best=y if y.upper()>best.upper() else best
    mT=mu(arb(T),g); assert mT.upper()<0
    tail=(-rho*arb(T)).exp()/(-mT)
    best=best if best.upper()>tail.upper() else tail
    return best/(1-e0*Tb)
def norm(g,emax=57,M=4000):
    # upper Riemann sum of (2 cphi a^2)^2 eta^{3+4g}: integrand = c*eta^p/(1+nu eta^2/2)^2, monotone pieces -> use max of endpoints per cell
    cphi2=R0*nu; s=arb(0); h=arb(emax-6)/M
    f=lambda e:4*cphi2*e**(3+4*g)/(1+nu*e*e/2)**2
    for i in range(M):
        a=6+h*i; b=a+h; fa=f(a); fb=f(b); s+= (fa if fa.upper()>fb.upper() else fb)*h
    return s.sqrt()
print('e0',e0)
rows=[]
for rho in [0]:
  for g in [0.02,0.05,0.1,0.15,0.2,0.3]:
    if rho==0 and g<0.05: continue
    G=Gam(arb(g),arb(rho)); n=norm(arb(g)); Z=2*G*n/R0.sqrt()
    print('rho %.3f gap %.2f Gamma %.4f norm %.1f Z2par %.1f'%(rho,g,up(G),up(n),up(Z)),' Y(b69,Z1=0) %.3e  Y(b260) %.3e'%(1/(4*(up(Z)+23)*69),1/(4*(up(Z)+23)*260)))
