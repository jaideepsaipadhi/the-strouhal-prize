"""D3 + D5 ON THE REAL BLOCK (cylinder wall, real steady base flow, corrected far field).

D3 (floating): ||A^{-1}||_inf, i.e. the sup-data -> sup-solution bound, under N-DOUBLING over a factor >= 4
in N (the §17 lesson: a 1.33x range cannot tell a stable norm from sqrt(N) drift). Rows of A are scaled as
continuous-operator values (verified by D2's MMS), so a grid-independent limit is what a bounded operator
must produce; sqrt(N) growth would mean the discrete norm is not an operator norm.

D5 (certified, arb): for the floating matrix A itself (the discrete operator, entries exact dyadics),
    E = I - Abar A computed in BALL arithmetic,  rho = ||E||_inf (rigorous upper bound),
    ||A^{-1}||_inf <= ||Abar||_inf / (1 - rho)       whenever rho < 1,
with Abar = floating inverse (need not be rigorous). Both lam = 0 (steady: E2 / B1) and lam = 0.4i
(the k=1 block below Re_c: Galdi's L_2 at a non-resonant frequency) are certified.
What this does NOT certify: the gap between this matrix and the PDE operator -- that is D4.
"""
import time, numpy as np, scipy.sparse.linalg as spla
from flint import arb_mat, acb_mat, arb, acb
import steadyom, hopfom

def J_at(Nr, Nt, Rn, Re, lam):
    a, psi, om, D, _ = steadyom.solve(Nr, Nt, Rn, Re, verbose=False, amap=0.75)
    R = a.r[:, None]
    U1 = (steadyom.dth(psi, a)/R)*np.cos(a.T) - (-steadyom.dxi(psi, a.dxi)/R)*np.sin(a.T)
    U2 = (steadyom.dth(psi, a)/R)*np.sin(a.T) + (-steadyom.dxi(psi, a.dxi)/R)*np.cos(a.T)
    a.lam_e = lam; a.symbol()
    return a.assemble(U1, U2, steadyom.dxi(om, a.dxi)/R, steadyom.dth(om, a)).tocsc()

def inf_norm_inv(J, Nt, restrict):
    """||A^{-1} P||_inf, P = zero the psi-WALL rows (psi_0 = 0 is imposed EXACTLY, so those rows carry
    no defect; their data lives in a trace space, and in sup norm they produce omega ~ data/h^2)."""
    mask = np.ones(J.shape[0])
    if restrict: mask[:Nt] = 0.0
    lu = spla.splu(J.tocsc()); JT = spla.splu(J.T.tocsc().conj())
    op = spla.LinearOperator(J.shape, matvec=lambda x: mask*JT.solve(np.ravel(x)), rmatvec=lambda x: lu.solve(mask*np.ravel(x)), dtype=complex)
    return spla.onenormest(op, t=4)

print("D3: ||A^{-1}||_inf under N-doubling  (Re = 40, R_n = 8, steady base)")
print("   Nr x Nt     N     full(0)    RESTRICTED lam=0   RESTRICTED lam=0.4i")
for (Nr, Nt) in ((16, 16), (32, 32), (64, 64)):
    t = time.time()
    J0 = J_at(Nr, Nt, 8.0, 40.0, 0.0); J1 = J_at(Nr, Nt, 8.0, 40.0, 0.4j)
    print("   %3dx%3d  %6d   %9.3f     %9.4f          %9.4f   (%.0f s)" % (Nr, Nt, 2*Nr*Nt+1,
          inf_norm_inv(J0, Nt, False), inf_norm_inv(J0, Nt, True), inf_norm_inv(J1, Nt, True), time.time()-t), flush=True)

print("\nD5: CERTIFIED ||A^{-1}||_inf on the real block (arb)")
for (Nr, Nt, lam) in ((16, 16, 0.0), (16, 16, 0.4j), (24, 20, 0.0)):
    t = time.time()
    A = J_at(Nr, Nt, 8.0, 40.0, lam).toarray()
    Ab = np.linalg.inv(A); N = A.shape[0]
    if lam == 0.0:
        A = A.real; Ab = Ab.real
        MA = arb_mat(A.tolist()); MB = arb_mat(Ab.tolist()); ONE = arb(1)
    else:
        MA = acb_mat([[acb(x.real, x.imag) for x in row] for row in A])
        MB = acb_mat([[acb(x.real, x.imag) for x in row] for row in Ab]); ONE = acb(1)
    P = MB*MA
    rho = arb(0); nb = arb(0)
    for i in range(N):
        s = arb(0); sb = arb(0)
        for j in range(N):
            e = (ONE if i == j else 0) - P[i, j]
            s += abs(e); sb += (abs(MB[i, j]) if j >= Nt else arb(0))
        if s > rho or not (s < rho): rho = arb(max(float(rho.upper()), float(s.upper())))
        nb = arb(max(float(nb.upper()), float(sb.upper())))
    bound = float(nb.upper())/(1 - float(rho.upper()))
    print("   %dx%d lam=%s  N=%d   rho <= %.3e   certified ||A^{-1}P||_inf <= %.6f   (float %.6f)  (%.0f s)"
          % (Nr, Nt, lam, N, float(rho.upper()), bound, np.abs(Ab[:, Nt:]).sum(1).max(), time.time()-t), flush=True)
