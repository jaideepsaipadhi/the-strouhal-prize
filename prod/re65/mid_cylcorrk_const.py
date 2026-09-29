# Evaluates the closed-form constants of mid_cylcorrk_LEMMA.md (formula evaluation only, float + mpmath check).
from mpmath import mp, mpf, sqrt, atan, cos, sin, exp, log, pi, besselk, mpc
mp.dps=30
nu=mpf('0.04'); R=25; OmMax=mpf('0.40')
worst=0
for k in range(0,6):
    beta=sqrt(1+4j*nu*k*OmMax)/(2*nu); z=beta*R; X=abs(z); phi=atan(4*nu*k*OmMax)/2
    for m in range(1,25):
        p=m-mpf(1)/2; n=m+mpf(1)/2; q=p/(2*X)
        up=(1-q)**(-n)                                   # F_m(X) <= E e^{pu/2X}
        y=X/cos(phi); a=n/(2*y)
        lowF= (1+a)**p if p>=1 else mpf(1)               # Jensen / trivial
        sec=(p*phi/(2*X))**2/2*n*(n+1)*(1-q)**(-(n+2))    # second-order term
        ustar=pi*X/(p*phi) if phi>0 else mpf(10)**9
        tail=2*2**n*exp(-(mpf(1)/2-q)*ustar)
        CS=up/(lowF-sec-tail)
        c0=cos(phi/2)/sqrt(1+1/(4*X))
        C=CS/c0; worst=max(worst,C)
        if m in (1,12,24): print(k,m,float(CS),float(c0),float(C))
print('worst C =',float(worst))
# sanity: actual ratio check at a few points
for k in (1,5):
  beta=sqrt(1+4j*nu*k*mpf('0.3825'))/(2*nu)
  for m in (24,):
    for s in (1.01,1.5,4):
      rm=abs(besselk(m,beta*R*s)/besselk(m,beta*R)); r0=abs(besselk(0,beta*R*s)/besselk(0,beta*R))
      print('check',k,m,s,float(rm/r0))
