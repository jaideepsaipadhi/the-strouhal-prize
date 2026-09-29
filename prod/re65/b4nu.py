"""B4 (numerical): nu'(Re_c) from the analytic bordered root, two Re values bracketing the 64x32 R100 Re_c=47.858.
Also |dg/dlam| at the root: a SIMPLE zero of g (with <p,Bq0> != 0) is the numerical face of B2."""
import numpy as np, scipy.sparse.linalg as spla, steadyom, hopfom, hopfpt
Nr, Nt, Rn = 64, 32, 100.0
a, psi, om, D, _ = steadyom.solve(Nr, Nt, Rn, 47.80, verbose=False, amap=0.75)
F = hopfpt.fields(a, psi, om); J0 = hopfpt.Jl(a, F, 0.0); B = hopfom.Bmat(a)
v, V = spla.eigs(J0, k=10, M=B, sigma=0.02+0.40j, which='LM')
i = [q for q in np.argsort(-v.real) if v[q].imag > 0.05][0]; b = B @ V[:, i]; c = V[:, i]
lams = {}
for Re in (47.80, 47.92):
    a, psi, om, D, _ = steadyom.solve(Nr, Nt, Rn, Re, verbose=False, amap=0.75, init=(psi, om, D))
    F = hopfpt.fields(a, psi, om)
    lam = hopfpt.root_lam(a, F, v[i] if not lams else list(lams.values())[-1], b, c); lams[Re] = lam
    h = 1e-5; dg = (hopfpt.gval(a, F, lam + h, b, c) - hopfpt.gval(a, F, lam - h, b, c))/(2*h)
    print("Re=%.2f  lam = %+.8f %+.8fi   |dg/dlam| at root = %.3e" % (Re, lam.real, lam.imag, abs(dg)), flush=True)
nup = (lams[47.92] - lams[47.80])/0.12
print("nu'(Re_c) ~ %+.6e %+.6ei   ->  Re nu' = %+.4e  (H3: nonzero%s)" % (nup.real, nup.imag, nup.real, ", positive = unstable above Re_c" if nup.real > 0 else ""))
