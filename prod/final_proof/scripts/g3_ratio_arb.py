# 16_IFACE_BDRY_G3_K0A §5: arb check of the exact wall-layer multiplier on the unit circle.
#   R_n(z) = z K_n(z) / K_{n-1}(z)  (K_{-1} = K_1),  z = kappa0 = s e^{i pi/4},  s = sqrt(|k| Omega / nu) >= 3.8.
#   Claim checked: |R_n(z) - z| <= 2 (n + 1)  on n in [0, N] at nbox+1 EXACT points s in [3.8, S] (arb point values).
#   NOT a covering certificate: flint's acb.bessel_k returns uninformative enclosures for ball arguments
#   (radius 1e-2 -> +/-0.25), so a certificate needs a derivative (Lipschitz) bound per box -- OPEN (16 §5).
#   Beyond N or S: NOT covered (uniform Debye asymptotics needed) -> reported as OPEN in 16 §5.
# Usage: python3 g3_ratio_arb.py N S nbox     smoke: python3 g3_ratio_arb.py 20 40 200   pod: python3 g3_ratio_arb.py 2000 3000 200000
import sys
from flint import acb, arb, ctx
ctx.prec = 512
N = int(sys.argv[1]); S = float(sys.argv[2]); nbox = int(sys.argv[3])
e = acb(1, 1)/arb(2).sqrt()
lo = 3.8; worst = arb(0); fails = 0
import math
edges = [lo*math.exp(math.log(S/lo)*i/nbox) for i in range(nbox+1)]
for i in range(nbox+1):
    ctx.prec = max(512, int(12*edges[i]) + 256)   # flint K_n(complex) loses ~s bits
    s = arb(edges[i])
    z = e*s
    Kprev = z.bessel_k(1)          # K_{-1} = K_1
    Kn = z.bessel_k(0)
    for n in range(0, N+1):
        R = z*Kn/Kprev
        q = abs(R - z)/(n+1)
        if not (q < 2): fails += 1; print("FAIL/unresolved", n, s, q); break
        if q.upper() > worst.upper(): worst = q
        Kprev, Kn = Kn, (z.bessel_k(n+1))
print("boxes", nbox, "N", N, "S", S, "fails", fails, "max ratio <=", worst.upper())
