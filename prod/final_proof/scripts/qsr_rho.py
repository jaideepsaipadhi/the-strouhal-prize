#!/usr/bin/env python3
"""139 (qsr): rho^ (109's recursion, doc80 T* composites: lam_tcB = 0.921, kap_c = 0.046, r1 = 0.3923) at tail bound
X = 86 * ratio, for the ratios measured in 139.  Run: python3 scripts/qsr_rho.py > scripts/qsr_rho.log.  Float, IND."""
import sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from px13_tstar import rho_hat
import a13b_fc_kp as fk
lam, kc, r1 = 0.921, 0.046, 0.3923
for lab, rat in (("ratio 1 (118 target)", 1.0), ("0.85/(1-q*), q*=0.15", 1.0), ("32.1/86 (model g_T(T*), k>=100)", 32.1/86),
                 ("39.4/86 (model g_T(T*), k=25)", 1.2124/(nu := 2/65)/86), ("ratio T*/T_B k=25: 1.21", 1.2124/1.0023),
                 ("ratio T*/T_B k=100: 1.038", 1.0365/0.9985), ("0.85/(1-q*), q*=0.354 (k=289)", 0.85/(1-0.3535)),
                 ("0.85/(1-q*), q*=0.897 (k=25)", 0.85/(1-0.8969))):
    X = fk.gT*rat
    print(f"{lab:38s} X={X:7.1f}  rho^={rho_hat(lam, kc, r1, X):.3f}")
