# 21_BDRY_G3_CONSTS §2.1: COMPUTED-RIGOROUS (arb) upper bound for the P-REC path constant of 16 §3.2
#   C_P := sup_{y in A} W(y) * int_{gamma(y)} ds / W,  A = {98 <= r <= 99},  W^2 = (1+r)(1+r(1-cos th)),
#   gamma(y): radial segment on th = pi from rho = 98.5 to r(y), then the arc of radius r(y) from th = pi to th(y).
# By the symmetry th -> -th it suffices to take th in [0, pi].  Monotonicity used (all elementary):
#   W(r, th) increasing in r and in th on [0, pi];  1/W(r, phi) decreasing in phi  => left Riemann sums are upper bounds;
#   arc term r * int_th^pi dphi / W(r, phi) <= r_hi * int_{th_lo}^pi dphi / W(r_lo, phi).
#   radial term <= |r - 98.5| / W(98, pi).
# Usage: python3 cp_cert.py [nphi] [nr]   (default 20000 x 20, ~15 s)
import sys
from flint import arb
nphi = int(sys.argv[1]) if len(sys.argv) > 1 else 20000
nr = int(sys.argv[2]) if len(sys.argv) > 2 else 20
pi = arb.pi(); h = pi/nphi
def W(r, th): return ((1 + r)*(1 + r*(1 - th.cos()))).sqrt()
best = arb(0); arg = None
Wrad = W(arb(98), pi)
for j in range(nr):
    rlo = arb(98) + arb(j)/nr; rhi = arb(98) + arb(j+1)/nr
    # cumulative upper sums S[i] >= int_{phi_i}^pi dphi / W(rlo, phi), phi_i = i h
    f = [1/W(rlo, i*h) for i in range(nphi)]       # left endpoints (upper values)
    S = [arb(0)]*(nphi+1); acc = arb(0)
    for i in range(nphi-1, -1, -1):
        acc = acc + h*f[i]; S[i] = acc
    rad = max(abs(rlo - arb(98.5)).upper(), abs(rhi - arb(98.5)).upper())
    radt = arb(rad)/Wrad
    for i in range(nphi):                           # theta box [phi_i, phi_{i+1}]
        val = W(rhi, (i+1)*h)*(radt + rhi*S[i])
        if val.upper() > best.upper(): best = val; arg = (float(rlo.mid()), i)
print("C_P <=", best.upper(), " attained near r =", arg[0], " theta_box =", arg[1], "/", nphi, "* pi")
