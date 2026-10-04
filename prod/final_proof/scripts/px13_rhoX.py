#!/usr/bin/env python3
"""109 (px13): rho^ vs the tail inverse bound X = g_T for the T* composites (px13_tstar logs; p x2 summary typed in
from the completed rows, the k=289,m=603 row timed out).  Threshold X* with rho^ = 1.  <1 s. Float, IND."""
import math
import a13b_fc_kp as fk
from px13_tstar import rho_hat
G_, CU = fk.MAIN[0], fk.MAIN[2]
rows = {"doc80 T*": (0.3923, 0.0196, 0.0193, 0.0011, 0.204), "far p x2 T*": (0.3923, 0.0144, 0.0142, 0.0006, 0.443),
        "doc80 T_B rho's, lamS=0 (91 row)": (0.3923, 0.0196, 0.0839, 0.0093, 1.0)}
for lab, (r1, r0, p1, p0, s2) in rows.items():
    lam = CU*r1 + G_*r0; kc = CU*p1 + G_*p0
    lo, hi = 1.0, 5000.0
    for _ in range(60):
        mid = math.sqrt(lo*hi)
        (lo, hi) = (mid, hi) if rho_hat(lam, kc, r1, mid) < 1 else (lo, mid)
    print(f"{lab}: lam_tcB={lam:.3f} kap_c={kc:.3f} | rho^(g_T=86)={rho_hat(lam, kc, r1, fk.gT):.3f} "
          f"rho^(g_T/sin)={rho_hat(lam, kc, r1, fk.gT/math.sqrt(s2)):.3f} | X* (rho^=1) = {lo:.1f} = g_T x{lo/fk.gT:.2f};  1/sin={1/math.sqrt(s2):.2f}")
