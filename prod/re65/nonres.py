"""NON-RESONANCE: i k Om is not in the spectrum, for 2 <= k <= 69.

The thirteenth-closeout reduction: k >= 70 closes by the Neumann series IN X itself (2 C_k ||w||_X < 1,
crossing at k_0 ~ 70), so only finitely many k need the machine -- and the L^2 -> X transfer is not used
anywhere.

Each run is ONE sparse solve: A(lam_e) = J - lam_e B at lam_e = i k Om, and the test is that A is
nonsingular with a BOUNDED inverse. The quantity reported is ||A^{-1}||_inf (the N-stable norm; the
ninth closeout's rule is that only divergence/solution-operator-form norms converge, and this is one).
J is the Jacobian at the CONVERGED steady state, so this is non-resonance for the real linearisation."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla, steady2d as S, hopf2d as H

def run(Nr=61, Nt=48, Rn=8.0, Re=50.0, Om=None, kmax=69):
    nu = 2.0/Re
    ps, om, r, th, step, FD = S.solve(Nr, Nt, Rn, Re, verbose=False)
    J = H._jac(S, ps, om, r, th, nu, Nr, Nt)
    n = Nr*Nt
    d = np.zeros(2*n)
    for i in range(1,Nr-1):
        for j in range(Nt): d[n+i*Nt+j] = 1.0
    B = sp.diags(d).tocsr()
    if Om is None:
        le,_,_ = H.run(Nr=Nr,Nt=Nt,Rn=Rn,Re=Re)   # get Om from the Hopf mode itself
        Om = le.imag
    print("  steady Newton step %.2e;  Om = %.6f  (St = %.4f);  N = %d" % (step, Om, Om/np.pi, 2*n))
    print("    k      ||A(i k Om)^{-1}||_inf     verdict")
    worst = 0.0; bad = []
    for k in range(2, kmax+1):
        A = (J - 1j*k*Om*B).tocsc()
        lu = spla.splu(A)
        # ||A^{-1}||_inf = ||A^{-T}||_1 by Hager-Higham
        luT = spla.splu(A.T.tocsc())
        op = spla.LinearOperator(A.shape, matvec=luT.solve, rmatvec=lu.solve, dtype=complex)
        nv = spla.onenormest(op)
        worst = max(worst, nv)
        ok = np.isfinite(nv) and nv < 1e8
        if not ok: bad.append(k)
        if k <= 6 or k % 10 == 0 or k == kmax:
            print("   %4d        %14.4f           %s" % (k, nv, "ok" if ok else "RESONANT"))
    print()
    print("  worst over 2 <= k <= %d :  ||A^{-1}||_inf = %.4f" % (kmax, worst))
    print("  resonant k: %s" % (bad if bad else "NONE -- non-resonance HOLDS on 2 <= k <= %d" % kmax))
    return worst, bad

if __name__ == '__main__':
    run()
