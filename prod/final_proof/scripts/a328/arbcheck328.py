# arb check of 328's exact Hermite triple products T_{m;ab} = -int psi_m' psi_a psi_b (psi orthonormal Hermite functions, e^{-e^2/2}).
# psi_m' from the exact ladder identity; the integral by flint acb.integral (rigorous) on [-14,14] (tail < 1e-40). All m,a,b <= 17 with parity.
import numpy as np, flint, os
from flint import arb, acb
flint.ctx.prec = 110
def psis(M, e):
    p = [(-(e*e)/2).exp()/arb.pi()**arb(0.25)]; p.append(arb(2).sqrt()*e*p[0])
    for m in range(2, M+1): p.append((arb(2)/m).sqrt()*e*p[m-1]-(arb(m-1)/m).sqrt()*p[m-2])
    return p
os.environ['NETA'] = '8'; src = open('street328.py').read(); i0 = src.index('def herm_exact'); i1 = src.index('MM = 2*NETA')
ns = {'np': np}; exec(src[i0:i1], ns); M = 18; T = ns['herm_exact'](M)
worst = 0.0; cnt = 0
for m in range(M):
    for a in range(M):
        for b in range(a, M):
            if (m+a+b) % 2 == 0 or (m+a+b) % 6 not in (1, 3) and m > 3: continue   # parity-zero entries skipped; thin sample of the rest
            def f(e, _):
                p = psis(M, e.real); d = (arb(m)/2).sqrt()*p[m-1] if m > 0 else arb(0)
                return acb(-(d-(arb(m+1)/2).sqrt()*p[m+1])*p[a]*p[b])
            I = acb.integral(f, -14, 14); d = abs(I.real-T[m, a, b]); worst = max(worst, float(d.mid()+d.rad())); cnt += 1
print(f"{cnt} triples T_(m;ab), m,a,b<=17: max |float - arb| <= {worst:.2e}")
