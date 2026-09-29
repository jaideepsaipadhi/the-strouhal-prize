# 08 EXT-BDRY: tail |x| >= RT = 1e6 of the overlap constants (arb ball arithmetic; see 08 §4.3).
from flint import arb, acb
nu=arb(2)/65; a=1/(2*nu); RT=arb(10)**6; U0=arb(3); pi=arb.pi(); s2=arb(2).sqrt()
eps=99/RT; c=99/RT.sqrt()
# What = sup_{rho in [98,99]} oint_rho ds/W(y) = What(99) (monotone, 08 §4.3)
rho=arb(99); B=2*rho; m=B/(1+B)
What=(rho/(1+rho).sqrt())*4*acb(m).elliptic_k().real/(1+B).sqrt()
def F(s0):  # sup_{s>=s0} sqrt(s) e^{-as}
    if (s0-1/(2*a)).lower()>=0: return s0.sqrt()*(-a*s0).exp()
    return (2*a*arb(1).exp()).rsqrt()
rl=RT-99
pref=((1+RT)/rl).sqrt()*(pi/(2*a)).sqrt()
A=a/pi+s2/(4*pi*rl); Bc=(s2*a/(2*pi))*(2/rl).sqrt()*(1+3/(8*a*rl)).sqrt()
def G_hi(u0,u1):
    s0=u0*u0/(2*(1+eps))
    return pref*(1+(c+u1)**2).sqrt()*((-a*s0).exp()*A+Bc*F(s0))
N=3000; Gs=arb(0)
for k in range(N):
    g=G_hi(U0*k/N,U0*(k+1)/N); Gs=max(Gs,arb(g.upper()))
GU0=G_hi(U0,U0)
fac=(1+RT)*(1+(c+U0)**2)
pot0A=s2/(2*pi)*fac.sqrt()/rl; P1A=arb(8.4)*fac.sqrt()/(RT-98); PNA=fac.sqrt()/(2*pi*rl)
W2B=((1+RT)*(1+2*RT)).sqrt()
pot0B=s2/(2*pi)*W2B/rl; P1B=arb(8.4)*(199*(1+RT)).sqrt()/(RT-98); PNB=W2B/(2*pi*rl)
tiny=arb("1e-100")
k0=1+nu/98+2*nu
QvA=What*(k0*(Gs+pot0A)+2*nu*P1A+PNA); QvB=What*(k0*(GU0+pot0B+tiny)+2*nu*P1B+PNB)
QqA=What*(Gs+pot0A); QqB=What*(GU0+pot0B+tiny)
for n,v in [("What",What),("supG",Gs),("G(U0)",GU0),("pot0A",pot0A),("pot0B",pot0B),("P1B",P1B),("PNB",PNB),("QvA",QvA),("QvB",QvB),("QqA",QqA),("QqB",QqB)]:
    print(n, v.str(8,radius=False), "upper", float(v.upper()))
