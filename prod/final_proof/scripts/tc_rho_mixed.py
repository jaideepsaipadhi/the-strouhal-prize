#!/usr/bin/env python3
"""143: rho^ for the MIXED representation (trial tail T_perp, test tail T*): by Lemma 143-I the Schur complement is
the same operator; with test rows in T* the tail-row Stokes cross vanishes (lamS = kapS = 0), while the core response
to the forward cross uses the trial representative T_perp, whose rho1/rho0 equal T_B's on doc80 (tc_rho_perp.log:
identical to 4 digits).  Values: doc80 from px13_tstar_p1.0.log sups, p x2 from px13_tstar_p2.0.log (T_B columns).
Threshold X* (rho^ = 1) in g_T.  < 1 s. Float, IND."""
import math, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import a13b_fc_kp as fk
from px13_tstar import rho_hat
G_, CU = fk.MAIN[0], fk.MAIN[2]
rows = {"doc80  mixed (T_perp trial, T* test)": (0.3923, 0.0196, 0.0839, 0.0093),
        "p x2   mixed (T_perp trial, T* test)": (0.3923, 0.0144, 0.0344, 0.0019),
        "doc80  full T* (109)": (0.3923, 0.0196, 0.0193, 0.0011)}
for lab, (r1, r0, p1, p0) in rows.items():
    lam = CU*r1 + G_*r0; kc = CU*p1 + G_*p0
    lo, hi = 1.0, 5000.0
    for _ in range(60):
        mid = math.sqrt(lo*hi); (lo, hi) = (mid, hi) if rho_hat(lam, kc, r1, mid) < 1 else (lo, mid)
    print(f"{lab}: lam_tcB={lam:.3f} kap_c={kc:.3f} rho^(g_T=86)={rho_hat(lam, kc, r1, fk.gT):.3f}  X*={lo:.1f} (= g_T x{lo/fk.gT:.2f})")
