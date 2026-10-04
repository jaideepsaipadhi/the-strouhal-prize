"""ricq244.py -- doc 244: fix of the arb238 Riccati Q certificate at CUT = 5 (m = 1..MRIC).
Diagnosis: arb238's cert() evaluates p, V = -(p_x^2 + 2 p p_xx) on cell balls by naive monomial sums (pev); at CUT = 5 the
dependency overestimate of V on a ball (~1/L^4 * O(10^4) * rad) exceeds the Riccati slack eta, so every certificate fails.
Fix: centered (mean-value) enclosures  f(ball) in f(mid) + [-rad, rad] * sup|f'|(ball)  for the exact polynomials
4 p^2 and V (numpy Polynomial in tau, integer coefficients / L^j), plugged into arb238.riccati unchanged.
usage: LAY=core|ext WS=D CUT=5 python3 ricq244.py m1 m2 ..."""
import sys, os, time
import numpy as np
import arb238 as B
from flint import arb
L = B.L; P1, P2, P3 = B.P1p, B.P2p, B.P3p
Lf = float(L.mid())
# exact polynomials in tau (float coefficients are exact small integers times powers of 1/L handled in arb)
def poly_arb(coefs, scale):   # returns f(t) = scale * sum c_i t^i  with centered-form enclosure on balls
    c = [arb(float(v)) for v in coefs]
    d = [arb(float(v)) for v in np.polynomial.Polynomial(coefs).deriv().coef] if len(coefs) > 1 else [arb(0)]
    def f(t):
        m = arb(t.mid()); r = arb(t.rad())
        val = sum(ci*m**i for i, ci in enumerate(c))
        der = abs(sum(di*t**i for i, di in enumerate(d)))
        return scale*(val + arb(0, 1)*r*der) if r > 0 else scale*val
    return f
# 4 p^2 = 4 P1^2 / L^2 ;  V = -(P2^2/L^4 + 2 P1 P3 / L^4)  (p = -P1/L, p_x = -P2/L^2, p_xx = -P3/L^3)
P4 = poly_arb((4*P1*P1).coef, 1/L**2)
PV = poly_arb((-(P2*P2 + 2*P1*P3)).coef, 1/L**4)
B.p_x_orig = B.p_x
def Pc(t): return P4(t)
if __name__ == '__main__':
    for ms in sys.argv[1:]:
        m = int(ms); t0 = time.time()
        mu = B.riccati(m, lambda t: 4*B._pf(t)**2, lambda t: -(B._pxf(t)**2 + 2*B._pf(t)*B._pxxf(t)), Pc, PV, 4*float(B.PINF.upper())**2)
        an, tag = B.Qbound(m)
        q = (arb(mu).sqrt().upper() if mu else None)
        print(f"m={m} Riccati Q <= {q} (certified: {mu is not None})   arb238 Qbound {float(an.upper()):.4f} [{tag}]  [{time.time()-t0:.1f}s]", flush=True)
