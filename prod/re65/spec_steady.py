"""spec_: steady spectral solve (K=0) by Newton-GMRES with the FD (Orszag) preconditioner; smoke test."""
import sys, time, numpy as np, spec_core
N, Np, Re = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3])
t0 = time.time()
S = spec_core.Spec(N, Np, 0, 100.0)
R = S.r[None, :, None]; T = S.theta[None]
psi = (R - 1/R)*np.sin(T); om = 0*psi
x = S.pack(psi, om, 0.0, 0.0, Re)
x, nr, h = spec_core.newton(S, x, 'steady', Retarget=Re, tol=1e-9, maxit=15)
print("steady Re=%.3f  C_D=%.8f  |R|=%.1e  (%.0fs)" % (Re, x[-3], nr, time.time()-t0))
np.save("spec_steady_%d_%d_Re%g.npy" % (N, Np, Re), x)
