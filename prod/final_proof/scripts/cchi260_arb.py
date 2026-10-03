"""260: C_chi (tail209 closed-form route) and the T2/T3 ring sups for the C2 smootherstep cut chi = 1 - s(log(r/a)/L) on S = [a,b].
s = 6t^5-15t^4+10t^3: sup|s'| = 15/8, sup|s''| = 10/sqrt3, sup|s'''| = 60.   CUT=3 reproduces tail209 (3/2, 6, 12).
Radial: chi' = -s'/(rL); Delta chi = -s''/(r L)^2; |grad^2 chi| <= (s2/L + s1)/(a^2 L); |grad Delta chi| <= (s3/L + 2 s2)/(a^3 L^2).
||Delta chi||_S^2 = 2pi/(a^2 L^3) int_0^1 s''(t)^2 e^{-2Lt} dt (acb.integral). RIGOROUS (arb).  usage: CUT=5 python3 cchi260_arb.py"""
import os
from flint import arb, acb
CUT = int(os.environ.get('CUT', '5')); TP = 2*arb.pi()
if CUT == 3: s1, s2, s3 = arb(3)/2, arb(6), arb(12); spp = lambda t: 6 - 12*t
else: s1, s2, s3 = arb(15)/8, 10/arb(3).sqrt(), arb(60); spp = lambda t: 60*t*(1 - t)*(1 - 2*t)
def cchi(S0, S1):
    a, b = arb(S0), arb(S1); L = (b/a).log()
    Lam = ((b**2*(2*b.log()-1) - a**2*(2*a.log()-1))/4).sqrt()
    c1sup = s1/(a*L); lapsup = s2/(a*L)**2
    I = acb.integral(lambda t, _: spp(t)**2*acb.exp(-2*acb(L)*t), 0, 1).real
    nlap = (TP*I/(a**2*L**3)).sqrt()
    ln_ = (b**2*(2*(b/a).log()-1) + a**2)/4
    c1 = nlap*(a.log()/TP).sqrt(); c2 = 2*c1sup + lapsup*ln_.sqrt()
    return dict(Lambda=Lam, chi1=c1sup, hess=(s2/L + s1)/(a*a*L), lapchi=lapsup, dlap=(s3/L + 2*s2)/(a**3*L**2),
                nlap=nlap, c1=c1, c2=c2, Cchi=(c1**2 + c2**2).sqrt())
if __name__ == '__main__':
    print('CUT', CUT)
    for nm, S in (('core S1', (37, 50)), ('ext S2', (20, 24))):
        r = cchi(*S); print(nm, ' '.join(f"{k}={float(v.upper()):.6g}" for k, v in r.items()))
