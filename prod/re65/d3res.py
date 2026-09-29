"""D3 resolution test: k=2 weighted certificate at R200 vs Nr. Hypothesis: the 1700 is under-resolution of the
k=2 wake wave (wavelength 2pi/(2 Om) ~ 8.5) on the log grid, dr(R) = R ln R/(Nr-1)."""
import sys, numpy as np, scipy.sparse as sp, d5fast
Nt, Rn, Re, Om = 32, float(sys.argv[2]), 47.86, 0.3696
for Nr in map(int, sys.argv[1].split(',')):
    A = d5fast.J_at(Nr, Nt, Rn, Re, 2j*Om)
    n = Nr*Nt; r = np.repeat(np.exp(np.linspace(0, np.log(Rn), Nr)), Nt)
    dc = np.concatenate([r, np.ones(n), [1.0]]); dr = np.concatenate([1/r**2, (1+r)**2, [1.0]])
    N, k, rho, b, dt = d5fast.certify((sp.diags(dr) @ A @ sp.diags(dc)).tocsc(), Nt)
    print("R%g Nr=%d  dr(R)=%.2f  (k=2 wavelength 8.5)  rho<=%.1e  weighted bound <= %.1f  (%.0fs)"
          % (Rn, Nr, Rn*np.log(Rn)/(Nr-1), rho, b, dt), flush=True)
