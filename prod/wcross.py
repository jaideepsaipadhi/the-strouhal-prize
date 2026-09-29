"""THE CROSSING, BY COUNTING. N = number of eigenvalues of the pencil in a fixed disc straddling the
imaginary axis at the Hopf frequency, as a function of Re, then as a function of R_n at fixed Re.

WHAT CLOSES ITEM 4: N = 0 below Re_c and N = 1 above (the upper member of the conjugate pair), with the
SAME INTEGER at R_n = 32, 64, 128. The domain-truncation error then only has to be TOO SMALL TO MOVE AN
INTEGER -- a condition that (C8-ff-K) = 0.2718 and e^{-R_n/L} bound explicitly. That is what makes this
route rigorous where a converged sigma was never affordable.
"""
import numpy as np, steadyom, winding

CTR = 0.0 + 0.45j      # disc straddling the imaginary axis at the Hopf frequency
RAD = 0.25

print("disc: centre %+.2f%+.2fi  radius %.2f" % (CTR.real, CTR.imag, RAD), flush=True)

print("\n--- N vs Re at R_n = 32 (N must jump 0 -> 1 at the crossing) ---", flush=True)
for Re in (40.0, 44.0, 48.0, 52.0):
    a, psi, om, D, h = steadyom.solve(116, 96, 32.0, Re, verbose=False, amap=0.85)
    w, mx, n, ok = winding.count(a, psi, om, CTR, RAD, npts=128)
    print("   Re=%5.1f  N = %-5s max|darg|=%.4f npts=%4d %s  C_D=%.4f"
          % (Re, w, mx, n, "CERTIFIED" if ok else "NOT CERTIFIED", D), flush=True)

print("\n--- N vs R_n at Re = 48 (the INTEGER must not move) ---", flush=True)
for Rn, Nr, Nt in ((32.0, 116, 96), (64.0, 139, 128), (128.0, 162, 160)):
    a, psi, om, D, h = steadyom.solve(Nr, Nt, Rn, 48.0, verbose=False, amap=0.90)
    w, mx, n, ok = winding.count(a, psi, om, CTR, RAD, npts=128)
    print("   R_n=%6.1f  N = %-5s max|darg|=%.4f npts=%4d %s  C_D=%.4f"
          % (Rn, w, mx, n, "CERTIFIED" if ok else "NOT CERTIFIED", D), flush=True)
