"""D5 in the NATURAL norm: psi measured as psi/r (velocity scale), psi-row data as data/r^2 (vorticity scale).
Same verified-BLAS certificate applied to  A_s = D_row A D_col  (a diagonal change of norm, exact in the
sense that ||A_s^{-1} P|| IS the operator norm in the scaled sup norms). Grid-stability is checked at fixed
R_n = 100 across two grids, and against R_n = 8."""
import numpy as np, scipy.sparse as sp
import steadyom, d5fast

def scaled(Nr, Nt, Rn, Re, lam):
    a, psi, om, D, _ = steadyom.solve(Nr, Nt, Rn, Re, verbose=False, amap=0.75)
    A = d5fast.J_at(Nr, Nt, Rn, Re, lam)
    n = Nr*Nt; r = np.repeat(np.exp(np.linspace(0, np.log(Rn), Nr)), Nt)
    dc = np.concatenate([r, np.ones(n), [1.0]])            # psi = r * psi~
    dr = np.concatenate([1.0/r**2, np.ones(n), [1.0]])     # psi rows / r^2
    return (sp.diags(dr) @ A @ sp.diags(dc)).tocsc()

for (Nr, Nt, Rn, Re, lam, tag) in ((32, 24, 8.0, 40.0, 0.0, "R8 lam=0"),
                                   (64, 32, 100.0, 46.0, 0.0, "R100 lam=0"),
                                   (95, 48, 100.0, 46.0, 0.0, "R100 lam=0 (production)"),
                                   (64, 32, 100.0, 46.0, 2*0.3597j, "R100 k=2"),
                                   (95, 48, 100.0, 46.0, 2*0.3597j, "R100 k=2 (production)")):
    N, k, rho, b, dt = d5fast.certify(scaled(Nr, Nt, Rn, Re, lam), Nt)
    print("  %3dx%3d  %-26s N=%5d  rho <= %.2e   scaled ||A^{-1}P||_inf <= %10.4f   (%.0f s)" % (Nr, Nt, tag, N, rho, b, dt), flush=True)
