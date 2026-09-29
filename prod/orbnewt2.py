"""§60's FALSIFIABLE PREDICTION, RUN CHEAPLY.

§60 derived that orbnewt's failure is the SCALAR SECTOR: the (Om, Re) columns are O(eps), the Re column
reaches the k=1 row only through sigma', so the 2x2 Schur complement is S ~ sigma' eps ~ 1e-6 -- and
orbnewt preconditioned those unknowns with the IDENTITY. Predicted mismatch 1/S ~ 1e6; observed step
inflation 3.37e6. This applies the four named fixes and checks the prediction.

  (1) field preconditioner: block-diagonal A_k, WITH the drag border at k=0, WITHOUT it at k>=1;
  (2) two tangent solves x_Om, x_Re from that same preconditioner;
  (3) the 2x2 J_S = [amp,phase functionals] applied to (x_Om, x_Re), INVERTED EXACTLY -- this is §9's
      J_S = [[-sigma',0],[-omega',1]], the matrix the whole eps-parametrisation is built around;
  (4) amplitude condition normalised as <om_1,phi>/eps = 1, removing one power of eps.

*** THE PREDICTION, stated before the run: the first step's SCALAR move must be O(|F|/|J|) ~ 3e-9, NOT
1e-2, and |F| must DROP rather than rise by 5e4. If it does not, the scalar sector is exonerated too and
the next suspect is the harmonic off-diagonal coupling. ***
"""
import os, numpy as np, scipy.sparse.linalg as spla
import steadyom, hopfom, orbit

K = orbit.K; Nr = orbit.Nr; Nt = orbit.Nt; Rn = orbit.Rn; AM = orbit.AM
EPS = float(os.environ.get('OEPS', '5e-4'))


def resid2(a, X, eps, phi):
    """orbit.resid with the amplitude row normalised by eps (fix 4)."""
    F = orbit.resid(a, X, eps, phi).copy()
    F[-2] /= eps; F[-1] /= eps
    return F


def main():
    a, psi0, om0, D0, hh = steadyom.solve(Nr, Nt, Rn, 50.0, verbose=False, amap=AM)
    _, _, _, _, le, vec = hopfom.hopf(Nr, Nt, Rn, 50.0, verbose=False, a=AM)
    n = a.n; Om0 = le.imag
    om1 = vec[n:2*n]/np.linalg.norm(vec[n:2*n]); phi = om1.copy()
    N = 2*n*(K+1) + 3
    X = np.zeros(N, complex)
    X[0:n] = psi0.ravel(); X[n:2*n] = om0.ravel(); X[-3] = D0; X[-2] = Om0; X[-1] = 50.0
    X[2*n:3*n] = EPS*vec[:n]/np.linalg.norm(vec[n:2*n]); X[3*n:4*n] = EPS*om1
    print("K=%d Nr=%d Nt=%d R_n=%.0f eps=%.1e   seed Om=%.5f Re=%.2f sigma=%+.5f"
          % (K, Nr, Nt, Rn, EPS, Om0, 50.0, le.real), flush=True)

    F = resid2(a, X, EPS, phi)
    print("  |F| = %.4e" % np.abs(F).max(), flush=True)

    # --- fix (1): block-diagonal field preconditioner, drag border ONLY at k = 0
    R = a.r[:, None]; T = a.T
    U1 = (steadyom.dth(psi0, a)/R)*np.cos(T) - (-steadyom.dxi(psi0, a.dxi)/R)*np.sin(T)
    U2 = (steadyom.dth(psi0, a)/R)*np.sin(T) + (-steadyom.dxi(psi0, a.dxi)/R)*np.cos(T)
    lus = []
    for k in range(K+1):
        a.lam_e = 1j*k*Om0; a.symbol()
        if k == 0: a.border()
        M = a.assemble(U1, U2, steadyom.dxi(om0, a.dxi)/R, steadyom.dth(om0, a)).tocsc()
        lus.append(spla.splu(M if k == 0 else M[:2*n, :2*n].tocsc()))

    def Pfield(v):
        out = np.zeros_like(v)
        for k in range(K+1):
            s = 2*n*k
            if k == 0:
                out[s:s+2*n] = lus[0].solve(np.concatenate([v[s:s+2*n], [0.0]]))[:2*n]
            else:
                out[s:s+2*n] = lus[k].solve(v[s:s+2*n])
        return out

    def Jv(v, t=1e-5):
        return (resid2(a, X + t*v, EPS, phi) - F)/t

    # --- fix (2): tangent solves for the two scalar columns
    eOm = np.zeros(N, complex); eOm[-2] = 1.0
    eRe = np.zeros(N, complex); eRe[-1] = 1.0
    bOm = Jv(eOm); bRe = Jv(eRe)
    xOm = Pfield(bOm[:2*n*(K+1)]); xRe = Pfield(bRe[:2*n*(K+1)])
    print("  |dF/dOm| = %.3e   |dF/dRe| = %.3e   (the O(eps) columns)"
          % (np.linalg.norm(bOm), np.linalg.norm(bRe)), flush=True)

    # --- fix (3): the exact 2x2 J_S from the amplitude and phase functionals
    def camp(df):
        z = np.vdot(phi, df[3*n:4*n])/EPS
        return np.array([z.real, z.imag])
    JS = np.column_stack([camp(xOm) - np.array([bOm[-2].real, bOm[-1].real]),
                          camp(xRe) - np.array([bRe[-2].real, bRe[-1].real])])
    print("  J_S = [[%+.4e %+.4e],[%+.4e %+.4e]]   det = %+.4e   cond = %.3e"
          % (JS[0, 0], JS[0, 1], JS[1, 0], JS[1, 1], np.linalg.det(JS), np.linalg.cond(JS)), flush=True)

    def Mv(v):
        out = np.zeros_like(v)
        out[:2*n*(K+1)] = Pfield(v[:2*n*(K+1)])
        try:
            s = np.linalg.solve(JS, np.array([v[-2].real, v[-1].real]))
        except np.linalg.LinAlgError:
            s = np.array([v[-2].real, v[-1].real])
        out[-3] = v[-3]; out[-2] = s[0]; out[-1] = s[1]
        return out

    Jop = spla.LinearOperator((N, N), matvec=Jv, dtype=complex)
    Mop = spla.LinearOperator((N, N), matvec=Mv, dtype=complex)
    d, info = spla.gmres(Jop, -F, M=Mop, rtol=1e-8, restart=80, maxiter=20)
    print("  gmres info=%d   |d| = %.4e   dOm = %.4e  dRe = %.4e  dD = %.4e"
          % (info, np.linalg.norm(d), d[-2].real, d[-1].real, d[-3].real), flush=True)
    F2 = resid2(a, X + d, EPS, phi)
    print("  *** |F| : %.4e  ->  %.4e   %s ***"
          % (np.abs(F).max(), np.abs(F2).max(),
             "PREDICTION HELD" if np.abs(F2).max() < np.abs(F).max() else "PREDICTION FAILED"), flush=True)
    print("     (well-conditioned scalar step would be ~ |F|/|J| ~ 3e-9; orbnewt gave 1e-2)", flush=True)


if __name__ == '__main__':
    main()
