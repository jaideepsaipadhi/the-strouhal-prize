from mpmath import mp, mpf, sqrt, exp, log, erfc, pi, findroot
mp.dps=30
nu=mpf(2)/65; D=mpf('1.3635'); R0=mpf(200); A=D/sqrt(4*pi*nu); Cmv=mpf('8.465')
etac=mpf('31.6'); a=etac/2
def Mf(m): return sqrt((1-exp(-2*m))/(2*m))/(1-exp(-m))
def marg(b,eta,c): return b*nu*((1-2*nu*b)*eta**2/2+1)-1-b*A*sqrt(nu)*eta*exp(-eta**2/4)-c
def Bopt(b,c):
    g=b*nu/2; best=None; eta=mpf(4)
    while eta<=16:
        m=marg(b,eta,c)
        if m>0:
            P=exp(g*eta**2)*Cmv*Mf(m)
            if best is None or P<best[0]: best=(P,eta,m)
        eta+=mpf('0.005')
    return best
def dex(eta,x=R0): return x*(sqrt(1+nu*eta**2/x)-1)
def Emax(b):
    best=-1e9;eta=etac
    while eta<=etac+2000:
        E=-2*b*dex(eta)+etac**2/4+a*(eta-etac); best=max(best,E); eta+=mpf('0.05')
    return best, 2*b*sqrt(nu*R0)-a
for b in (13,10):
    b=mpf(b); g=b*nu/2
    print('beta',b,'1-2nub',1-2*nu*b,'g',g,'bnu',b*nu,'transport coef',b*A*sqrt(nu))
    E,sl=Emax(b); print(' Emax(no M^2)',E,'slope',-sl,' offwake net rate',2*b-a/sqrt(nu*R0))
    for dp in ('1.78','2.51','3.82','10.3','25.7','33.4','64.1'):
        Ct=mpf('1.931')*(1+mpf(dp))+mpf('0.02'); c=mpf('0.0707107')*(mpf('1.931')+mpf('2.007')+Ct)
        P,eb,m=Bopt(b,c); lB=log(P)
        Ta=sqrt(sqrt(pi/(2*g-mpf('0.25')))*erfc(sqrt(2*g-mpf('0.25'))*eb)) if 2*g>0.25 else None
        print('  dp',dp,'c %.4f'%c,'eta_b %.3f'%eb,'m %.4f'%m,'Mf %.3f'%Mf(m),'B %.3e'%P,'lnB %.2f'%lB,
              'skew(cell e^b) %.1f'%(E+b+2*lB),'skew(cell e^{b*sqrt2}) %.1f'%(E+b*sqrt(2)+2*lB),'Ta', ('%.4f'%Ta if Ta else 'DIVERGES'))
# 221 T-a at eta_b 6.25
for g in (mpf('0.2'),10*nu/2):
    print('T-a g',g, sqrt(sqrt(pi/(2*g-mpf('0.25')))*erfc(sqrt(2*g-mpf('0.25'))*mpf('6.25'))))
# exact-d vs quadratic at eta_b, and exact margin factor x/r
for eb in (mpf('5.583'),mpf('6.25'),mpf('15.79')):
    s=nu*eb**2/R0; print('eta_b',eb,'beta*d_exact',13*dex(eb),'quad',mpf('0.2')*eb**2,'x/r',1/sqrt(1+s))
