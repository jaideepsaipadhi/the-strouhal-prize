# Z2_par with a decaying source e^{-rho (tau-tau0)} (needs a vorticity row sup W x^{s/2}|omega0|, rho = s/2).
# Response bound: (1/(1-e0 Tb)) sup_t int_0^t exp(int_s^t mu) e^{-rho s} ds, mu(u) = eps cc(eps) - (1-k(eps)) g, eps = e0 e^{-u/2}.
from mpmath import mp, mpf, sqrt, pi, exp, quad, log
import gg
mp.dps=20
nu=mpf(2)/65; D=mpf('1.3635'); R0=200; Tb=mpf('1.6754'); Cb=mpf('2.6629')
A=D/sqrt(4*pi*nu); e0=A/sqrt(R0)
def mu(u,g):
    e=e0*exp(-u/2); k=e*Cb/(1-e*Cb); cc=(Tb/2+1)/(1-e*Tb); return e*cc-(1-k)*g
def Gdec(g,rho,T=80,N=1600):
    # Euler/trapezoid ODE for y' = mu y + e^{-rho t}; y(0)=0; sup_t y  (upper via finer check)
    h=mpf(T)/N; y=mpf(0); best=0; t=mpf(0)
    for i in range(N):
        # exact step for linear ODE with frozen mu at max over step (mu increasing? eps decreasing -> mu decreasing in t), use mu(t) (upper, since mu decreasing)
        m=mu(t,g); src=exp(-rho*t)  # source decreasing: use value at left end (upper)
        y=y*exp(m*h)+src*((exp(m*h)-1)/m if m!=0 else h)
        t+=h; best=max(best,y)
    return best/(1-e0*Tb)
cphi=sqrt(R0*nu)
def norm(g,emax=57): return sqrt(quad(lambda e:(2*cphi/(1+nu*e**2/2))**2*e**(3+4*g),[6,emax]))
print('check rho=0 vs Gg (should be <=):')
for g in (0.1,0.2):
    print(g, float(Gdec(g,0,T=200,N=4000)), float(gg.Gg(nu,D,Tb,Cb,g)[0]))
for rho in (mpf(1)/2, mpf(1)/4, mpf(1)/8):
  for g in (0.0,0.02,0.05,0.1,0.15,0.2):
    G=Gdec(g,rho); n=norm(g); Z=2*G*n/sqrt(R0)
    print('rho %.3f gap %.2f Gdec %.3f norm %.0f Z2par %.0f  Y(b69) %.2e Y(b260) %.2e'%(rho,g,G,n,Z,1/(4*(Z+23)*69),1/(4*(Z+23)*260)))
