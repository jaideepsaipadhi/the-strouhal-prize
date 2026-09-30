# 248: C_mv(L) for the cos^2 cutoff with plateau |eta|<=L, ramp [L,L+3] (199 = L 3). arb.
from flint import arb, ctx
ctx.prec=120
pi=arb.pi(); kG=(8*pi)**arb(-0.25); kGp=(2*pi)**arb(0.25)/(4*pi.sqrt())
duh=kG+kG*arb(4)/3*(pi**2/18)+kGp*8*(pi/6); E125=arb(1.25).exp()
def supdr(L,N=3000):
    s=arb(0); L=arb(L)
    for i in range(N):
        e=L+arb(3)*arb(i).union(arb(i+1))/N
        v=(e/2)*(pi/6)*abs((pi*(e-L)/3).sin())
        if v.upper()>s.upper(): s=arb(v.upper())
    return s
def cmv(L): sh=supdr(L); return (duh+kG*arb(4)/3*sh)*E125, sh
if __name__=='__main__':
    print('Duhamel',duh.str(8))
    for L in ['1.855','2.58','3','4.855','5','5.3','5.58','6','7']:
        c,sh=cmv(L); print('L',L,'sup(eta/2)|psi\'|',sh.str(6),'C_mv',c.str(6))
