# 44 §5 (item e): PROVED closed-form bounds for the b-row weights c_0, c_1 (not covered by 39 L5), evaluated in arb.
#   |K_v(w)| <= K_v(Re w) (Re w > 0; integral representation K_v(w) = int_0^inf e^{-w cosh t} cosh(vt) dt),
#   sup_theta W <= sqrt6 r (r >= 1), x K_1(x) decreasing (d/dx = -x K_0 < 0), x K_0(x) decreasing (d/dx = K_0 - x K_1 < 0),
#   K_1 decreasing.  With kappa = s e^{i pi/4}, Re(kappa r) = s r/sqrt2 =: x:
#   c_0 = sup W |g_0'| <= sqrt6 sqrt2 x K_1(x)|_{r=1} / |K_0(kappa)| = sqrt6 s K_1(s/sqrt2)/|K_0(kappa)|
#   c_1 = sup W (|g_1'| + |g_1|/r),  g_1' = -kappa[K_0(kappa r) + K_1(kappa r)/(kappa r)]/K_1(kappa)
#       <= sqrt6 sup_r [ s r K_0(x) + 2 K_1(x) ]/|K_1(kappa)| = sqrt6 [ s K_0(s/sqrt2) + 2 K_1(s/sqrt2) ]/|K_1(kappa)|
# compared with the float grid sups of 39 (wallblock_hybrid.c_weights).   Usage: python3 brow_c01.py [Omega]
import sys, math
from flint import arb, acb, ctx
ctx.prec = 600
sys.argv = sys.argv[:2]
OM = float(sys.argv[1]) if len(sys.argv) > 1 else 0.42
import numpy as np
import wallblock_hybrid as WH
NU = arb(2)/65
for k in [3, 26, 100, 287, 1000, 3000]:
    s = (arb(k)*arb(OM)/NU).sqrt()
    kap = acb(s/arb(2).sqrt(), s/arb(2).sqrt()); x = s/arb(2).sqrt()
    c0 = arb(6).sqrt()*s*x.bessel_k(1)/acb.bessel_k(kap, 0).abs_lower()
    c1 = arb(6).sqrt()*(s*x.bessel_k(0) + 2*x.bessel_k(1))/acb.bessel_k(kap, 1).abs_lower()
    f0, fc = WH.c_weights(float(s.mid()), 4)
    print("k=%5d s=%7.3f  c0 <= %.5g (float sup %.5g, ratio %.3f)   c1 <= %.5g (float sup %.5g, ratio %.3f)" %
          (k, float(s.mid()), float(c0.upper()), f0, float(c0.upper())/f0, float(c1.upper()), fc[0], float(c1.upper())/fc[0]))
