"""GAP 1, STEP 2: THE FIRST CONTINUATION STEP — matrix-free Newton on the harmonic ladder.

The residual is orbit.resid, gated at eps = 0 against the steady solve (9.04e-13 vs 9.1e-13, §57).
Jacobian-vector products by complex-step-free finite differences; GMRES preconditioned by the
BLOCK-DIAGONAL single-harmonic operators A_k = omann.assemble(lam_e = i k Om), which is exactly the
matrix certom certified (rho = 2.34e-8). The off-diagonal harmonic coupling is left to GMRES -- which is
the whole point: it is INVERTED, never expanded, so §48's a-budget never enters.
"""
import os, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla
import omann, steadyom, hopfom, orbit

K = orbit.K; Nr = orbit.Nr; Nt = orbit.Nt; Rn = orbit.Rn; AM = orbit.AM


def precond(a, X, psi0, om0):
    """block-diagonal A_k^{-1}; built once per Newton step from the current mean flow."""
    ps, om, D, Om, Re = orbit.fields(a, X)
    a.nu = 2.0/Re; a.lam = 1.0/(2*a.nu)
    R = a.r[:, None]; T = a.T
    p0 = ps[0].real; o0 = om[0].real
    U1 = (steadyom.dth(p0, a)/R)*np.cos(T) - (-steadyom.dxi(p0, a.dxi)/R)*np.sin(T)
    U2 = (steadyom.dth(p0, a)/R)*np.sin(T) + (-steadyom.dxi(p0, a.dxi)/R)*np.cos(T)
    lus = []
    for k in range(K+1):
        a.lam_e = 1j*k*Om; a.symbol()
        if k == 0: a.border()
        M = a.assemble(U1, U2, steadyom.dxi(o0, a.dxi)/R, steadyom.dth(o0, a)).tocsc()
        lus.append(spla.splu(M))
    return lus


def main():
    eps_t = float(os.environ.get('OEPS', '2e-3'))
    print("first continuation step: K=%d Nr=%d Nt=%d R_n=%.0f  target eps=%.1e" % (K, Nr, Nt, Rn, eps_t), flush=True)
    a, psi0, om0, D0, hh = steadyom.solve(Nr, Nt, Rn, 50.0, verbose=False, amap=AM)
    _, _, _, _, le, vec = hopfom.hopf(Nr, Nt, Rn, 50.0, verbose=False, a=AM)
    n = a.n; Om0 = le.imag
    om1 = vec[n:2*n]/np.linalg.norm(vec[n:2*n]); phi = om1.copy()
    N = 2*n*(K+1)+3
    X = np.zeros(N, complex)
    X[0:n] = psi0.ravel(); X[n:2*n] = om0.ravel(); X[-3] = D0; X[-2] = Om0; X[-1] = 50.0
    print("  seed: C_D=%.4f Om=%.4f Re=%.2f sigma=%+.5f" % (D0, Om0, 50.0, le.real), flush=True)

    for eps in (5e-4, 1e-3, eps_t):
        if eps == 5e-4:
            X[2*n:3*n] = eps*vec[:n]/np.linalg.norm(vec[n:2*n]); X[3*n:4*n] = eps*om1
        print("  --- eps = %.2e ---" % eps, flush=True)
        for it in range(8):
            F = orbit.resid(a, X, eps, phi)
            nrm = np.abs(F).max()
            print("     it %d  |F| = %.4e   Om=%.5f Re=%.4f D=%.4f"
                  % (it, nrm, X[-2].real, X[-1].real, X[-3].real), flush=True)
            if nrm < 1e-9: break
            lus = precond(a, X, psi0, om0)
            def Jv(v):
                t = 1e-7*max(1.0, np.abs(X).max())/max(1e-30, np.abs(v).max())
                return (orbit.resid(a, X+t*v, eps, phi) - F)/t
            def Mv(v):
                out = np.zeros_like(v)
                for k in range(K+1):
                    s = 2*n*k; blk = np.concatenate([v[s:s+2*n], [0.0]])
                    out[s:s+2*n] = lus[k].solve(blk)[:2*n]
                out[-3:] = v[-3:]
                return out
            Jop = spla.LinearOperator((N, N), matvec=Jv, dtype=complex)
            Mop = spla.LinearOperator((N, N), matvec=Mv, dtype=complex)
            d, info = spla.gmres(Jop, -F, M=Mop, rtol=1e-6, restart=60, maxiter=12)
            if info != 0: print("       gmres info=%d (continuing)" % info, flush=True)
            X = X + d
        print("     -> Om=%.6f  Re=%.5f  C_D=%.5f" % (X[-2].real, X[-1].real, X[-3].real), flush=True)


if __name__ == '__main__':
    main()
