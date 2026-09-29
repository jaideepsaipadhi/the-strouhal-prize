"""THE ANALYTIC SPARSE LADDER JACOBIAN + KELLER BORDERED SOLVE. No finite differences on the fields,
no dense matrix, no SVD.

THE ROW-SCALING QUESTION IS SETTLED, AND §67's ANSWER WAS WRONG. a.assemble builds the Jacobian of
steadyom.residual, and orbit.resid's rows are the SAME rows character for character: R^2 on the psi
row, 1/R^2 on the om row, the same wall row (om + 0.5 om_1 + 3 psi_1/h^2), the same outer rows, and
assemble's `-le` on the om diagonal matching orbit.resid's `-1j k Om`. The index maps agree too:
P(i,j) = i*Nt + j, O(i,j) = n + i*Nt + j, i.e. [psi.ravel(), om.ravel()] = [G.ravel(), F.ravel()].
*** THE ROW SCALINGS NEVER DIFFERED. §67's explanation of the p mismatch was my FOURTH wrong
explanation of it. The actual defect was in leftnull.py's EXTRACTION: assemble returns 2n+1 rows --
it carries the DRAG ROW and the D COLUMN -- and I took the left null vector of the full 961x961 instead
of the ladder's 960x960 k=1 block, which has neither. ***

THE BLOCK FORMULA. adv_k = sum_{j'} U[j'] . grad O[k-j'] with X[-m] = conj(X[m]) and X[m] = 0 for
|m| > K. The Jacobian in use is the REAL-DIRECTION derivative (columns probed with real e_j), so a
perturbation moves X and conj(X) together and the holomorphic and antiholomorphic parts ADD:
      block (k,j), j >= 1 :  U_eff = U[k-j] + U[k+j] ,  W_eff = O[k-j] + O[k+j]
      block (k,0)         :  U_eff = U[k]           ,  W_eff = O[k]
      linear part (Laplacians, boundary rows, -i k Om) ONLY on the diagonal, via le = i k Om.
assemble is AFFINE in (U,W) -- Base(le) + Adv(U) + Coup(W), every U/W entry appearing linearly and only
on interior rows -- so an OFF-DIAGONAL block is  assemble(U_eff,W_eff) - assemble(0,0)  at the same le,
which also strips the boundary rows that must not appear off the diagonal.

SANITY CHECKS OF THE FORMULA, before any code ran:
   (0,0) -> U[0], O[0]                      = the steady Jacobian.                            OK
   (1,1) -> U[0]+U[2], O[0]+O[2]            = mean flow (+ 2nd harmonic); at K=1 just U[0].    OK
   (0,1) -> U[-1]+U[1], O[-1]+O[1]          = the Reynolds-stress coupling, O(eps).            OK
   (1,0) -> U[1], O[1]                      = O(eps).                                          OK

SCALARS. D enters only the k=0 psi outer row (-Rn s_src, gated `if k == 0`); Om and Re enter
non-polynomially (nu = 2/Re and the DtN symbol). All three columns are taken by CENTRAL differences --
6 residual evaluations for the whole Jacobian instead of N. The three scalar ROWS are analytic:
rd from assemble's drag row, and for amp = <phi,om_1> - eps the real-direction rows are
Re(conj(phi)) and Im(conj(phi)) on the om_1 columns.

FREE PRECISION: F is EXACTLY quadratic in the fields, so central differences are EXACT there (the
quadratic term cancels), which is why the scalar columns use them too.

THIS RUN: (1) assemble J analytically; (2) VERIFY against forward-difference columns at random indices
-- the trap that has bitten this ledger repeatedly, so it is checked and not assumed; (3) p by inverse
iteration on the 2n x 2n k=1 diagonal block (correct extraction this time); (4) Keller bordered sparse
LU solve [[J, p],[tau^H, 0]] and a Newton run against orbfix.py's |F| 2.9472e-07 -> 4.4417e-11.
"""
import os, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla
import steadyom, hopfom, orbit


def fields_of(a, X, K):
    n = a.n
    ps, om = [], []
    off = 0
    for k in range(K+1):
        ps.append(X[off:off+n].reshape(a.Nr, a.Nt)); off += n
        om.append(X[off:off+n].reshape(a.Nr, a.Nt)); off += n
    return ps, om, X[off].real, X[off+1].real, X[off+2].real


def _UW(a, ps, om, K):
    """U[m] = (u_r, u_th) and O[m] for m = -K..K, with X[-m] = conj(X[m])."""
    P = {0: ps[0]}; O = {0: om[0]}
    for k in range(1, K+1):
        P[k] = ps[k]; O[k] = om[k]; P[-k] = np.conj(ps[k]); O[-k] = np.conj(om[k])
    R = a.r[:, None]
    U = {m: (steadyom.dth(P[m], a)/R, -steadyom.dxi(P[m], a.dxi)/R) for m in P}
    return U, O


def analytic_J(a, X, eps, phi, K, Om=None, Re=None):
    """The ladder Jacobian, sparse, assembled analytically except the 3 scalar columns."""
    n = a.n; N = 2*n*(K+1) + 3
    ps, om, D, Om_, Re_ = fields_of(a, X, K)
    if Om is None: Om = Om_
    if Re is None: Re = Re_
    a.nu = 2.0/Re; a.lam = 1.0/(2*a.nu)
    U, O = _UW(a, ps, om, K)
    r, T = a.r, a.T; R = r[:, None]
    Z = np.zeros((a.Nr, a.Nt), complex)

    def rot(u):
        ur, ut = u
        return ur*np.cos(T) - ut*np.sin(T), ur*np.sin(T) + ut*np.cos(T)

    def get(d, m):
        return d[m] if m in d else None

    rows, cols, vals = [], [], []

    def add(M, r0, c0, keep_extra_row=False, keep_extra_col=False):
        M = M.tocoo()
        for rr, cc, vv in zip(M.row, M.col, M.data):
            if vv == 0: continue
            if rr == 2*n:
                if not keep_extra_row: continue
                R_ = N-3
            else:
                R_ = r0 + rr
            if cc == 2*n:
                if not keep_extra_col: continue
                C_ = N-3
            else:
                C_ = c0 + cc
            rows.append(R_); cols.append(C_); vals.append(vv)

    for k in range(K+1):
        a.lam_e = 1j*k*Om; a.symbol()
        if k == 0: a.border()
        for j in range(K+1):
            if j == 0:
                ue = get(U, k); we = get(O, k)
            else:
                u1, u2 = get(U, k-j), get(U, k+j)
                w1, w2 = get(O, k-j), get(O, k+j)
                if u1 is None and u2 is None: ue = None
                elif u2 is None: ue = u1
                elif u1 is None: ue = u2
                else: ue = (u1[0]+u2[0], u1[1]+u2[1])
                we = (w1 if w2 is None else (w2 if w1 is None else w1+w2))
            if ue is None and we is None and j != k:
                continue
            Ur, Ut = rot(ue) if ue is not None else (Z, Z)
            W = we if we is not None else Z
            M = a.assemble(Ur, Ut, steadyom.dxi(W, a.dxi)/R, steadyom.dth(W, a))
            if j != k:
                M = M - a.assemble(Z, Z, Z, Z)
            add(M, 2*n*k, 2*n*j,
                keep_extra_row=(k == 0 and j == 0), keep_extra_col=(k == 0 and j == 0))

    # amplitude rows: real-direction derivative of <phi,om_1> - eps
    if K >= 1:
        base = 2*n*1 + n
        for i in range(n):
            c = np.conj(phi[i])
            if c.real != 0: rows.append(N-2); cols.append(base+i); vals.append(c.real)
            if c.imag != 0: rows.append(N-1); cols.append(base+i); vals.append(c.imag)

    J = sp.csr_matrix((vals, (rows, cols)), shape=(N, N), dtype=complex).tolil()

    # ---- the 3 scalar columns: EXACT wherever the DtN symbol is not involved, FD only on the
    # outer row.  omann.symbol is NOT closed-form differentiable -- q2 applies tanh to np.real(q2)
    # (non-holomorphic), chi uses min(frac/abs(z), ucap) and np.clip (non-smooth switches), and
    # s_src differentiates quad() of Bessel kve/ive.  But the symbol touches ONLY the outer row
    # (i = Nr-1); Lam depends on the grid alone.  So:
    #   Re : d(nu)/dRe = -2/Re^2 times Lap(om_k)/R^2 on INTERIOR om rows (the 1/h^2-scaled part),
    #        plus the drag row.  EXACT.   psi rows and wall rows: identically 0.
    #   Om : -i k om_k on INTERIOR om rows.  EXACT.  Everything else 0.
    #   D  : only the k=0 psi outer row (-Rn s_src) and the drag row; magnitude O(1).
    # FD supplies the outer rows, where entries are O(1) rather than O(1/h^2).
    a.lam_e = 0.0; a.symbol(); a.border()
    t = 1e-6
    for c in (N-3, N-2, N-1):
        e = np.zeros(N, complex); e[c] = 1.0
        col = (orbit.resid(a, X + t*e, eps, phi) - orbit.resid(a, X - t*e, eps, phi))/(2*t)
        if c == N-1:                                    # Re
            dnu = -2.0/Re**2
            for k in range(K+1):
                lap = (steadyom.d2xi(om[k], a.dxi) + steadyom.d2thw(om[k], a))/R**2
                blk = col[2*n*k+n:2*n*k+2*n].reshape(a.Nr, a.Nt).copy()
                blk[1:-1] = dnu*lap[1:-1]               # interior: exact
                col[2*n*k+n:2*n*k+2*n] = blk.ravel()
                pb = col[2*n*k:2*n*k+n].reshape(a.Nr, a.Nt).copy()
                pb[:-1] = 0.0                           # psi rows carry no nu except the outer row
                col[2*n*k:2*n*k+n] = pb.ravel()
        elif c == N-2:                                  # Om
            for k in range(K+1):
                blk = col[2*n*k+n:2*n*k+2*n].reshape(a.Nr, a.Nt).copy()
                blk[1:-1] = -1j*k*om[k][1:-1]           # interior: exact
                col[2*n*k+n:2*n*k+2*n] = blk.ravel()
                pb = col[2*n*k:2*n*k+n].reshape(a.Nr, a.Nt).copy()
                pb[:] = 0.0                             # psi rows: no Om at all
                col[2*n*k:2*n*k+n] = pb.ravel()
            col[N-3] = 0.0                              # drag row has no Om
        nz = np.nonzero(np.abs(col) > 1e-16)[0]
        for i in nz: J[i, c] = col[i]
    return J.tocsc()


def main():
    K = int(os.environ.get('LK', '1'))
    Nr = int(os.environ.get('LNR', '24')); Nt = int(os.environ.get('LNT', '20'))
    Rn = float(os.environ.get('LRN', '8.0')); AM = float(os.environ.get('LAM', '0.60'))
    EPS = float(os.environ.get('LEPS', '1e-2'))
    REC = float(os.environ.get('LREC', '26.901815'))
    orbit.K = K; orbit.Nr = Nr; orbit.Nt = Nt; orbit.Rn = Rn; orbit.AM = AM

    def mode_at(Re, prev=None, itmax=12, relax=0.6, tol=1e-10):
        a, psi, om, D0, _ = steadyom.solve(Nr, Nt, Rn, Re, verbose=False, amap=AM)
        le, vec, _ = hopfom.modes(a, psi, om, 0.0, 8, 0.02+0.45j, prev=prev)
        for _ in range(itmax):
            new, vec, _ = hopfom.modes(a, psi, om, le, 8, 0.02+0.45j, prev=vec)
            step = abs(new-le); le = le + relax*(new-le)
            if step < tol: break
        return a, psi, om, D0, le, vec

    prev = None
    for Re in (20.0, 22.0, 24.0, 26.0):
        a, psi0, om0, D0, le, prev = mode_at(Re, prev)
    a, psi0, om0, D0, le, vec = mode_at(REC, prev)
    n = a.n; Om_c = le.imag; N = 2*n*(K+1) + 3
    om1 = vec[n:2*n]/np.linalg.norm(vec[n:2*n]); phi = om1.copy()
    ps1 = vec[:n]/np.linalg.norm(vec[n:2*n])
    print("K=%d Nr=%d Nt=%d R_n=%.0f  N=%d  Re_c=%.6f  Om_c=%.6f  eps=%.1e"
          % (K, Nr, Nt, Rn, N, REC, Om_c, EPS), flush=True)

    X = np.zeros(N, complex)
    X[0:n] = psi0.ravel(); X[n:2*n] = om0.ravel()
    X[-3] = D0; X[-2] = Om_c; X[-1] = REC
    X[2*n:3*n] = EPS*ps1; X[3*n:4*n] = EPS*om1

    import time
    t0 = time.time(); J = analytic_J(a, X, EPS, phi, K); t1 = time.time()
    print("\nanalytic J: %d x %d, nnz %d, built in %.2f s  (dense FD build was ~90 s at this size)"
          % (J.shape[0], J.shape[1], J.nnz, t1-t0), flush=True)

    # ---- VERIFY against forward differences on random columns (the trap; checked, not assumed) ----
    print("\nVERIFY analytic columns against forward-difference columns:", flush=True)
    F0 = orbit.resid(a, X, EPS, phi)
    rng = np.random.default_rng(0)
    idx = list(rng.choice(N-3, size=12, replace=False)) + [N-3, N-2, N-1]
    worst = 0.0
    for c in idx:
        e = np.zeros(N, complex); e[c] = 1.0
        fd = (orbit.resid(a, X + 1e-6*e, EPS, phi) - orbit.resid(a, X - 1e-6*e, EPS, phi))/2e-6
        an = np.asarray(J[:, c].todense()).ravel()
        den = max(np.linalg.norm(fd), 1e-30)
        rel = np.linalg.norm(an - fd)/den
        worst = max(worst, rel)
        print("   col %5d  |fd| = %.4e  rel.err = %.4e" % (c, np.linalg.norm(fd), rel), flush=True)
    print("   WORST relative column error = %.4e   (must be ~1e-8 or better)" % worst, flush=True)
    if worst > 1e-5:
        print("   *** MISMATCH -- the assembly is wrong, STOPPING before anything is built on it ***")
        return

    # ---- p by inverse iteration on the 2n x 2n k=1 diagonal block (correct extraction) ----
    print("\np by inverse iteration on the k=1 diagonal block (2n x 2n, no drag row/col):", flush=True)
    L1 = J[2*n:4*n, 2*n:4*n].tocsc()
    LU = spla.splu(L1.conj().T.tocsc())
    p = rng.standard_normal(2*n) + 1j*rng.standard_normal(2*n); p /= np.linalg.norm(p)
    for it in range(50):
        q = LU.solve(p); q /= np.linalg.norm(q)
        conv = 1.0 - abs(np.vdot(p, q)); p = q
        if conv < 1e-14: break
    print("   converged in %d its, ||L_1^H p|| = %.4e" % (it+1, np.linalg.norm(L1.conj().T@p)), flush=True)
    print("   psi_1 %.4f | om_1 %.4f      MEASURED (nullvec.py): psi_1 0.7687 | om_1 0.6385"
          % (np.linalg.norm(p[:n]), np.linalg.norm(p[n:])), flush=True)
    pfull = np.zeros(N, complex); pfull[2*n:4*n] = p

    # ---- tau, analytic ----
    h = 1e-3
    _, pp, op, Dp, _ = steadyom.solve(Nr, Nt, Rn, REC+h, verbose=False, amap=AM)
    _, pm, omm, Dm, _ = steadyom.solve(Nr, Nt, Rn, REC-h, verbose=False, amap=AM)
    tau = np.zeros(N, complex)
    tau[0:n] = ((pp-pm)/(2*h)).ravel(); tau[n:2*n] = ((op-omm)/(2*h)).ravel()
    tau[-3] = (Dp-Dm)/(2*h); tau[-1] = 1.0
    tau /= np.linalg.norm(tau)

    # ---- Keller bordered sparse solve, and Newton ----
    print("\nKELLER BORDERED SPARSE NEWTON  [[J, p],[tau^H, 0]]:", flush=True)
    Xc = X.copy()
    for it in range(8):
        F = orbit.resid(a, Xc, EPS, phi)
        nr = np.abs(F).max()
        print("   it %d  |F| = %.4e   Om = %.8f  Re = %.7f  C_D = %.6f"
              % (it, nr, Xc[-2].real, Xc[-1].real, Xc[-3].real), flush=True)
        if nr < 1e-12: print("   CONVERGED", flush=True); break
        Jc = analytic_J(a, Xc, EPS, phi, K)
        M = sp.bmat([[Jc, sp.csc_matrix(pfull.reshape(-1, 1))],
                     [sp.csc_matrix(tau.conj().reshape(1, -1)), None]], format='csc')
        rhs = np.concatenate([-F, [0.0]])
        try:
            sol = spla.spsolve(M, rhs)
        except Exception as e:
            print("   sparse solve failed: %s" % e, flush=True); break
        dX = sol[:N]
        lam = 1.0
        for _ in range(16):
            if np.abs(orbit.resid(a, Xc + lam*dX, EPS, phi)).max() < nr: break
            lam *= 0.5
        else:
            print("   no descent; |dX| = %.3e" % np.linalg.norm(dX), flush=True); break
        Xc = Xc + lam*dX
    nr = np.abs(orbit.resid(a, Xc, EPS, phi)).max()
    print("\n   RESULT |F| %.4e -> %.4e   (orbfix TSVD reached 4.4417e-11)"
          % (np.abs(F0).max(), nr), flush=True)
    print("   mu = Re - Re_c = %+.6e   mu/eps^2 = %+.6e   Om = %.8f"
          % (Xc[-1].real-REC, (Xc[-1].real-REC)/EPS**2, Xc[-2].real), flush=True)


if __name__ == '__main__':
    main()
