# 237: Lemma BX' constants. mpmath 30 dps, grids (IND-level grid search, closed-form pieces exact)
from mpmath import mp, mpf, sqrt, exp, log
mp.dps=30
nu=mpf(2)/65; D=mpf('1.3635'); R0=mpf(200); from mpmath import pi
A=D/sqrt(4*pi*nu); Cmv=mpf('8.465'); b=mpf(13); e0=1/sqrt(R0)
def Mf(m): return sqrt((1-exp(-2*m))/(2*m))/(1-exp(-m))
def dex(eta,x=R0): return x*(sqrt(1+nu*eta**2/x)-1)
def m0(eb):  # exact-geometry margin at x=R0 without M[f0] coefficient (228 mex with c=0)
    s=nu*eb**2/R0; return b*(dex(eb)*(1-2*nu*b)+nu)/sqrt(1+s)-1-b*A*sqrt(nu)*eb*exp(-eb**2/4)
def G(c,mu):  # int_0^inf (c e^{-s/2}-mu)_+ ds
    if c<=0: return mpf(0)
    if mu<=0: return 2*c
    return 2*c-2*mu-2*mu*log(c/mu) if c>mu else mpf(0)
def cdp(dp): Ct=mpf('1.931')*(1+dp)+mpf('0.02'); return e0*(mpf('1.931')+mpf('2.007')+Ct)
ef=e0*mpf('1.931')   # d_tau coefficient e^{-tau/2} f0
def Blin():
    best=None; eta=mpf(4)
    while eta<=10:
        m=m0(eta)
        if m>0:
            P=exp(mpf('0.2')*eta**2)*Cmv*Mf(m)
            if best is None or P<best[0]: best=(P,eta,m)
        eta+=mpf('0.005')
    return best
def Blip(dp):
    c=cdp(dp); best=None; eta=mpf(4)
    while eta<=10:
        m=m0(eta)
        if m>0:
            for th in [mpf(k)/20 for k in range(0,20)]:
                # rate after dividing by (1-ef e^{-s/2}): >= (1-th)m + (th m - [c/(1-ef) + ef m] e^{-s/2})
                cc=c/(1-ef)+ef*m
                P=exp(mpf('0.2')*eta**2)*Cmv*Mf((1-th)*m)*exp(G(cc,th*m))/(1-ef)
                if best is None or P<best[0]: best=(P,eta,m,th)
        eta+=mpf('0.02')
    return best
if __name__=='__main__':
  P,eb,m=Blin(); print('B_lin %.4e lnB %.3f eta_b %.3f m %.4f Mf %.4f'%(P,log(P),eb,m,Mf(m)))
  Emax=-26*dex(mpf('31.6'))+mpf('31.6')**2/4; print('Emax recomputed',Emax)
  for dp in ['1.78','2.51','3.82','10.3','25.7','33.4','64.1','100','150','200','250']:
      dp=mpf(dp); P,eb,m,th=Blip(dp)
      print('dp %6.2f c %.3f B_Lip %.3e lnB %.2f eta_b %.2f m %.3f th %.2f'%(dp,cdp(dp),P,log(P),eb,m,th))
  