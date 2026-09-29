"""ITEM 4 BY COUNTING. N = eigenvalues in the right-half-plane box, vs Re and vs R_n.

WHAT CLOSES IT: N = 0 below Re_c, N = 1 above, with the SAME INTEGER on coarse and fine grids and at
R_n = 32, 64, 128. Coarse grids are legitimate here BECAUSE THE ANSWER IS AN INTEGER.
"""
import numpy as np, steadyom, wbox

X0, X1, Y0, Y1 = 0.0, 0.60, 0.20, 0.80
print("box: Re in (%.2f, %.2f), Im in (%.2f, %.2f)" % (X0, X1, Y0, Y1), flush=True)

print("\n--- N vs Re,  R_n = 32, COARSE grid (Nr=60, Nt=48) ---", flush=True)
for Re in (38.0, 42.0, 46.0, 50.0, 54.0):
    a, psi, om, D, h = steadyom.solve(60, 48, 32.0, Re, verbose=False, amap=0.80)
    J, B = wbox.build(a, psi, om)
    N, mx, ns, ok = wbox.count_box(J, B, X0, X1, Y0, Y1)
    print("   Re=%5.1f  N = %-5s max|darg|=%.4f nside=%4d %-13s  C_D=%.4f"
          % (Re, N, mx, ns, "CERTIFIED" if ok else "NOT CERTIFIED", D), flush=True)

print("\n--- grid independence at Re = 50, R_n = 32 (the INTEGER must not move) ---", flush=True)
for Nr, Nt in ((60, 48), (90, 64), (120, 96)):
    a, psi, om, D, h = steadyom.solve(Nr, Nt, 32.0, 50.0, verbose=False, amap=0.80)
    J, B = wbox.build(a, psi, om)
    N, mx, ns, ok = wbox.count_box(J, B, X0, X1, Y0, Y1)
    print("   Nr=%4d Nt=%4d  N = %-5s max|darg|=%.4f %-13s  C_D=%.4f"
          % (Nr, Nt, N, mx, "CERTIFIED" if ok else "NOT CERTIFIED", D), flush=True)

print("\n--- DOMAIN independence at Re = 50 (the INTEGER must not move) ---", flush=True)
for Rn, Nr, Nt in ((32.0, 60, 48), (64.0, 72, 64), (128.0, 84, 80)):
    a, psi, om, D, h = steadyom.solve(Nr, Nt, Rn, 50.0, verbose=False, amap=0.85)
    J, B = wbox.build(a, psi, om)
    N, mx, ns, ok = wbox.count_box(J, B, X0, X1, Y0, Y1)
    print("   R_n=%6.1f  N = %-5s max|darg|=%.4f %-13s  C_D=%.4f"
          % (Rn, N, mx, "CERTIFIED" if ok else "NOT CERTIFIED", D), flush=True)
