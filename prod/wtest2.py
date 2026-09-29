"""VALIDATION OF THE WINDING COUNT. It must reproduce what the eigensolver already found.
At R_n = 8, Re = 46 the eigensolver gives lam = +0.0719 + 0.4501i, so a small circle around that point
must return 1, and circles in empty regions must return 0.
N must be a NON-NEGATIVE INTEGER (det(J - lam B) is a polynomial); anything else is under-resolution.
max|d arg| < pi/2 = 1.5708 certifies the phase unwrap.
"""
import numpy as np, steadyom, winding

a, psi, om, D, h = steadyom.solve(70, 64, 8.0, 46.0, verbose=False, amap=0.75)
print("steady C_D=%.4f |res|=%.1e" % (D, h[-1]), flush=True)

for ctr, rad, exp in ((0.072 + 0.450j, 0.03, "1  (the known eigenvalue)"),
                      (0.072 + 0.450j, 0.15, ">=1"),
                      (0.60 + 0.45j,   0.10, "0  (empty)"),
                      (0.30 + 1.60j,   0.10, "0  (empty)")):
    w, mx, n, ok = winding.count(a, psi, om, ctr, rad, npts=64)
    print("   centre %+.3f%+.3fi r=%.2f -> N = %-5s max|darg|=%.4f npts=%4d %s   expect %s"
          % (ctr.real, ctr.imag, rad, w, mx, n, "CERTIFIED" if ok else "NOT CERTIFIED", exp), flush=True)
