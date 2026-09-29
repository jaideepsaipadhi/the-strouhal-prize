"""k=0 and k=2 with the ANISOTROPIC data weight W^-p, W = sqrt(1+r) sqrt(1+r-x1); outputs psi/r, om."""
import sys, numpy as np, scipy.sparse as sp, d5fast, steadyom
Nr, Nt, Re, Om = 64, 48, 47.86, 0.3696
p = float(sys.argv[2])
for Rn in map(float, sys.argv[1].split(',')):
    a = steadyom.omann.Ann(Nr, Nt, Rn, 2/Re, 0.0, a=0.75)
    r = np.repeat(a.r, Nt); th = np.tile(a.th, Nr); x1 = r*np.cos(th); n = Nr*Nt
    W = np.sqrt(1 + r)*np.sqrt(1 + r - x1)
    for k in (0, 2):
        A = d5fast.J_at(Nr, Nt, Rn, Re, 1j*k*Om)
        dc = np.concatenate([r, np.ones(n), [1.0]]); dr = np.concatenate([np.ones(n), W**p, [1.0]])
        N, kk, rho, b, dt = d5fast.certify((sp.diags(dr) @ A @ sp.diags(dc)).tocsc(), Nt)
        print("R%-4g k=%d  data om*W^-%g  output psi/r, om   bound <= %.4g  (rho %.1e, %.0fs)" % (Rn, k, p, b, rho, dt), flush=True)
