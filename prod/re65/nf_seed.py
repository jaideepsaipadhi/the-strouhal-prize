"""THE HOPF NORMAL-FORM SEED for Stage C -- the O(eps^2) terms run_orbit was setting to zero.

WHY. run_orbit seeded harmonic 0 with the STEADY solution and harmonic 2 with zero. But the true orbit's
mean flow differs from the steady solution at O(eps^2), and that difference is driven by the Reynolds stress
of the oscillation -- it is what reshapes the boundary layer and carries the drag. MEASURED on the toy grid,
the missing u20 is 173x LARGER than the k=1 term the seed does include, which is why Newton damped to
alpha = 0.0625 and crawled.

THE EXPANSION.  F(u) = Omega B d_tau u + N(u),  u = x0 + eps u1 + eps^2 u2 + ...,  Omega = Om0 + eps^2 Om2.
With A = DN(x0) the steady Jacobian, B the mass operator, Q the (purely quadratic) advection:

   O(eps)  : (i Om0 B + A) v = 0                      -- the Hopf eigenvector, u1 = v e^{i tau} + c.c.
   O(eps^2): harmonic 0 :  A u20      = [Q(u1,u1)]_0   -- the MEAN-FLOW CORRECTION
             harmonic 2 : (A - 2i Om0 B) u22 = [Q(u1,u1)]_2

SIGN CONVENTION, checked against residual.py rather than assumed: the scaled residual there is
    pde_om = nu L om - i k Omega S om - N_k
so the operator for harmonic k is exactly assemble_D0(., k, Omega, .) = A - i k Omega B, and the quadratic
term enters with a MINUS. Collecting O(eps^2) therefore gives  A u2k = +N_k, with N_k as residual.nonlin
returns it for the state whose only nonzero harmonic is u1. (An earlier hand attempt used -N_0; the
magnitude was unaffected but the sign was wrong.)

VALIDITY. The expansion is ordered while eps^2||u20|| << eps||v||, i.e.
    eps  <<  1/(||A||_0 C_BS) = 1/(61.9 x 2.81) = 5.7e-3
with both constants already proved in the ledger (§15.1, §14). At Re = 54 the amplitude is ~0.18, about 30x
outside that radius -- so this seed is NOT a substitute for continuation. It is the rigorous way to get ONTO
the branch near Re_c; continuation carries it to the target.
"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))


def _bordered(g, M, PSI0, OM0, k, Om, nu, OS, W):
    """assemble_D0 for harmonic k, with the Oseen outer rows and the drag bordering (the 2D Stokes paradox
    makes the unbordered k=0 block singular, so the border is not optional at k=0)."""
    from d0full2 import assemble_D0
    import oseen_rows
    D = oseen_rows.patch_block(assemble_D0(g, M, PSI0, OM0, k, Om, nu, W=W), g, M, OS).tocsc()
    _, _, cD, rD, _ = oseen_rows.rows_and_borders(g, M, OS)
    return sp.bmat([[D, sp.csr_matrix(cD.reshape(-1, 1))],
                    [sp.csr_matrix(rD.reshape(1, -1)), sp.csr_matrix(np.array([[1.0 + 0j]]))]]).tocsc()


def second_order(g, M, PSI0, OM0, V_ps, V_om, Om0, nu, OS, W=None):
    """Given the steady state and the SCALED k=1 eigenvector, return (u20_ps, u20_om, u22_ps, u22_om, dD20).
    Two solves, both per-harmonic -- no coupled factorisation."""
    from residual import nonlin
    W = W if W else M
    nm = 2*M+1; NR = g.NR; n = NR*nm
    Z = np.zeros((NR, nm), complex)
    # harmonics 0 and 2 of Q(u1,u1) with u1 = V e^{i tau} + c.c.  (K=2 so nonlin returns k=0,1,2)
    Nk = nonlin(g, M, [Z, V_ps, Z], [Z, V_om, Z], 2)
    out = []
    from residual import rowops
    for k, rhs in ((0, Nk[0]), (2, Nk[2])):
        B = _bordered(g, M, PSI0, OM0, k, Om0, nu, OS, W)
        lu = spla.splu(B)
        # THE RHS MUST BE MASKED THE WAY THE RESIDUAL IS. residual.resid passes every PDE array through
        # rowops, which OVERWRITES the BC/matching rows; the operator B has those rows too. Feeding the
        # RAW nonlin output puts forcing on rows that carry boundary conditions, not the PDE.
        # MEASURED: half of ||N_0|| lived on those rows (||N_0|| = 98.19 vs the residual's true O(eps^2)
        # forcing 47.19), so u20 solved the wrong problem and cancelled nothing -- which is why the
        # epsilon-scaling arbiter returned exponent ~2.0 for BOTH signs.
        # The correction u2k satisfies HOMOGENEOUS BCs (the base state already meets the inhomogeneous
        # ones), so masking with a zero field is the right call.
        rhs = rowops(g, Z, rhs, 'om', psi=Z)
        b = np.zeros(2*n+1, complex); b[n:2*n] = rhs.ravel()      # + N_k, per the sign note above
        x = lu.solve(b)
        out.append((x[:n].reshape(NR, nm), x[n:2*n].reshape(NR, nm), x[-1]))
    (p20, o20, d20), (p22, o22, _) = out
    return p20, o20, p22, o22, d20


def validity(normA=61.9, C_BS=2.81):
    """eps_max = 1/(||A||_0 C_BS). Both constants are PROVED in the ledger, so the radius is analytic."""
    return 1.0/(normA*C_BS)
