from beta228 import *
import sys
b=mpf(13); E,_=Emax(b)
def mex(eb,c):
    s=nu*eb**2/R0; return b*(dex(eb)*(1-2*nu*b)+nu)/sqrt(1+s)-1-b*A*sqrt(nu)*eb*exp(-eb**2/4)-c
for dp in ('1.78','2.51','3.82','10.3','25.7','33.4','64.1'):
    Ct=mpf('1.931')*(1+mpf(dp))+mpf('0.02'); c=mpf('0.0707107')*(mpf('1.931')+mpf('2.007')+Ct)
    best=None; eta=mpf(4)
    while eta<=20:
        m=mex(eta,c)
        if m>0:
            P=exp(mpf('0.2')*eta**2)*Cmv*Mf(m)
            if best is None or P<best[0]: best=(P,eta,m)
        eta+=mpf('0.005')
    P,eb,m=best; lB=log(P)
    print(dp,'eta_b %.3f m %.4f Mf %.3f B %.3e lnB %.2f skew e^b %.1f e^{b rt2} %.1f'%(eb,m,Mf(m),P,lB,E+b+2*lB,E+b*sqrt(2)+2*lB))
