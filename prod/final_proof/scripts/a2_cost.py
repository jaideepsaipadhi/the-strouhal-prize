"""A2 option (b) costs. (i) physical-vs-demodulated x-bar counts from 35 §5 (MEASURED there),
converted to certinv cost ratios under 56's n^2*b law (b fixed) -- only relevant IF the certified
core were required to contain x-bar; (ii) phase-transfer bandwidths for the new (b) operations
(Q F, P_T F, L-coefficients): expansion of e^{i kap x1} (linear-S model, worst direction)
  radial per element (half-width h): Chebyshev coeffs 2|J_n(kap h)|,
  angular per ring r:                Fourier coeffs |J_m(kap r)|,
truncated where the coefficient tail < 2^-60 (tail summed). Float, INDICATIVE."""
import numpy as np
from scipy.special import jv
G_S = 0.437/0.85
raw = {1: 234, 2: 271, 4: 311, 8: 208, 16: 156, 25: 154}      # 35 §5 growing, c=0.85
dem = {1: 175, 2: 176, 4: 171, 8: 131, 16: 118, 25: 123}
frz_raw = {1: 253, 4: 372, 8: 509, 16: 760, 25: 1030}; frz_dem = {1: 207, 4: 208, 8: 210, 16: 216, 25: 222}
print("# (i) N_tot RAW/DEM and n^2 cost ratio (Np unchanged, 35)")
for k in raw: print("growing k=%2d  N ratio %.2f  cost ratio %.2f" % (k, raw[k]/dem[k], (raw[k]/dem[k])**2))
for k in frz_raw: print("frozen  k=%2d  N ratio %.2f  cost ratio %.1f" % (k, frz_raw[k]/frz_dem[k], (frz_raw[k]/frz_dem[k])**2))
print("# 47 energy-route block (q2=0.3): Nx=393, Np=779 > every growing RAW count (max 311) -> floor not binding")

def band(z, tol=2.0**-60):
    n = int(abs(z)) + 10
    while True:
        tail = sum(abs(jv(j, z)) for j in range(n, n+200))*2
        if tail < tol: return n
        n += 1
print("# (ii) phase-transfer bandwidth (extra modes to resolve e^{ikS} exactly to 2^-60)")
for k in [1, 8, 25, 50]:
    kap = k*G_S
    rad = [band(kap*h) for h in (0.25, 4.0)]
    ang = [band(kap*r) for r in (1.0, 12.0, 100.0)]
    print("k=%2d kap=%.2f  radial(h=0.25,4)=%s  angular(r=1,12,100)=%s" % (k, kap, rad, ang))
