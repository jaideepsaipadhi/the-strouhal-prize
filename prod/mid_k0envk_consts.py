# mid_k0envk: evaluate closed-form constant sqrt(1+R)/c0 and a float sanity check (not part of proof).
from mpmath import mp,mpf,sqrt,atan,cos,besselk,exp,pi
mp.dps=30; nu=mpf('0.04'); R=25; a=1/(2*nu)
X0=R/(2*nu); phi0=atan(4*nu*5*mpf('0.40'))/2  # =0.154851 (4nu|k|Omega<=0.32)
c0=cos(phi0/2)/sqrt(1+1/(4*X0))
CE=sqrt(1+R)/c0
print('c0=',c0,' C_E=',CE,' 1.064*C_E=',mpf('1.064')*CE, ' k=0 LemmaH:',sqrt(1+R)/(1-1/(8*a*R)))
# sanity: sup over grid of W*e^{a x1-aR}|K0(beta r)|/|K0(zeta)|
for k in (1,5):
  for Om in (mpf('0.1'),mpf('0.4')):
    b=sqrt(1+4j*nu*k*Om)/(2*nu); z=b*R; best=0
    for r in (25,25.5,27,30,40,80):
      for th in (0,0.02,0.05,0.1,0.3):
        x1=r*cos(th); d=r-x1
        v=sqrt((1+r)*(1+d))*exp(a*x1-a*R)*abs(besselk(0,b*r))/abs(besselk(0,z))
        best=max(best,v)
    print(k,float(Om),float(best))
