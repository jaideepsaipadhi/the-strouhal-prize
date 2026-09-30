from beta228 import *
b=mpf(13)
for dp,eb in (('2.51',mpf('6.25')),('33.4',mpf('12.015')),('64.1',mpf('15.785'))):
    Ct=mpf('1.931')*(1+mpf(dp))+mpf('0.02'); c=mpf('0.0707107')*(mpf('1.931')+mpf('2.007')+Ct)
    s=nu*eb**2/R0; xr=1/sqrt(1+s)
    base=xr*b*(dex(eb)*(1-2*nu*b)+nu); m=base-1-b*A*sqrt(nu)*eb*exp(-eb**2/4)-c
    print(dp,'m_quad',marg(b,eb,c),'m_exact(x=R0)',m,'Mf',Mf(m),'B',exp(b*dex(eb))*Cmv*Mf(m))
