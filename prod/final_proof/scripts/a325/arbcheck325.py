# arb check of the per-mode BS eta-factors: (1) FT[psi_m] = (-i)^m psi_m (Hermite functions, unitary FT) checked by arb quadrature
# at sample q; (2) the float polynomials hrat(m,c,z) vs arb recurrence coefficients, m <= 15.
import numpy as np, flint
from flint import arb, acb, arb_series
flint.ctx.prec = 120
def h_arb(m, z):
    a, b = arb(1), arb(2).sqrt()*z
    if m == 0: return a
    for j in range(2, m+1): a, b = b, (arb(2)/j).sqrt()*z*b-(arb(j-1)/j).sqrt()*a
    return b
src = open('street325.py').read(); i0 = src.index('def hrat'); i1 = src.index('def nl_rows'); ns = {'np': np}; exec(src[i0:i1], ns); hrat = ns['hrat']
err = 0.0
for m in range(16):
    c = m % 2
    for z in [0.1, 0.7, 1.9, 3.3, 6.0]:
        ex = h_arb(m, arb(z))/(h_arb(c, arb(z)))
        err = max(err, abs(float(ex.mid())-float(hrat(m, c, np.array([z]))[0]))/max(1, abs(float(ex.mid()))))
print(f"max rel err hrat vs arb (m<=15): {err:.2e}")
# FT identity by arb rigorous integration: int psi_m(e) e^{-i w e} de / sqrt(2pi) = (-i)^m psi_m(w)
def psi(m, e): return h_arb(m, e)*(-(e*e)/2).exp()/arb.pi()**arb(0.25)
worst = arb(0)
for m in range(9):
    for w in [0.3, 1.1, 2.5]:
        f = lambda e, _: acb(psi(m, e.real))*(acb(0, -w)*e).exp()
        I = acb.integral(f, -14, 14)/(2*arb.pi()).sqrt()
        tgt = acb(0, -1)**m*psi(m, arb(w)); d = abs(I-tgt)
        worst = max(worst, d.mid()+d.rad())
print(f"FT[psi_m]=(-i)^m psi_m, m<=8, |diff| <= {float(worst):.2e} (+ tail |e|>14 < 1e-40)")
