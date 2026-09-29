"""C7: COUPLED CERTIFICATE on harmonics |k| < k0 about a periodic orbit (block-banded in k, bandwidth K).

OPERATOR. Complexified linearisation about the real orbit x(t) = sum_{|m|<=K} x_m e^{imOm t}: unknowns
v_k (|k| < k0, each [psi_k, om_k] of size 2n), plus D (drag, k=0 only) and dOm (frequency), rows = the
orbit rows for |k| < k0 plus the phase row Im<phi, om_1> = 0.
    block (k,k)   = Base(ikOm) + Adv(x_0)          (omann.assemble at lam_e = ikOm, drag row/col at k=0)
    block (k,k-m) = Adv(x_m),  0 < |m| <= K         (assemble(U_m,W_m) - assemble(0,0): le-independent)
    column dOm    = d orbit.resid / d Om (central difference, exact: F quadratic; negative k by conj)
The real periodic problem is the conj-invariant real form of this complex-linear operator, so invertibility
and inf-norm bounds transfer (the complex system is the complexification).

CERTIFICATE (all O(nnz)). SuperLU: Pr*DF*Pc = L U + E, |E| <= g |L||U| (Higham Thm 9.3, complex g).
A := Pc U^-1 L^-1 Pr exactly (as an operator). With S_X, S_Y the diagonal norm weights,
   ||A||_{Y->X}  <= || S_X Pc <U>^-1 <L>^-1 Pr S_Y^-1 e ||_inf                   (|T^-1| <= <T>^-1)
   delta := ||A E||_{X->X} <= g || S_X Pc <U>^-1 <L>^-1 |L| |U| Pc^T S_X^-1 e ||_inf
   ||DF^-1||_{Y->X} <= ||A||/(1-delta)   if delta < 1.
Nonnegative triangular solves: no cancellation; relative rounding <= (1+u*(m+3))^depth - 1, inflated below.
NORMS: X: sup|psi|/r, sup W^2|om| (W at k=0), scalars 1.  Y: W^4 on interior om rows, 1 elsewhere.
USAGE: python3 -u ccert.py k0 [--est]
"""
import sys, time, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla
import omann, orbit, steadyom

U_ = 2.0**-53
def gam(k): return k*U_/(1-k*U_)
def gamc(k): return np.sqrt(2)*gam(k+2)/(1-np.sqrt(2)*gam(k+2))   # complex arithmetic (Higham 3.6)

NR, NT, RN, KO, AM = 64, 32, 100.0, 3, 0.75
FN = 'orbit_Re50_64x32_R100_K3.npy'; PHN = 'orbit_Re50_phi_64x32_R100.npy'


def setup():
    X = np.load(FN); phi = np.load(PHN)
    Re = X[-1].real; Om = X[-2].real
    a = omann.Ann(NR, NT, RN, 2.0/Re, 0.0, a=AM)
    orbit.K = KO
    return a, X, phi, Om, Re


def build(a, X, phi, Om, k0, verbose=True):
    t0 = time.time(); n = a.n; m2 = 2*n; Nr, Nt = a.Nr, a.Nt
    ps, om = [], []
    for k in range(KO+1):
        ps.append(X[m2*k:m2*k+n].reshape(Nr, Nt)); om.append(X[m2*k+n:m2*(k+1)].reshape(Nr, Nt))
    P = {0: ps[0]}; O = {0: om[0]}
    for k in range(1, KO+1):
        P[k] = ps[k]; O[k] = om[k]; P[-k] = np.conj(ps[k]); O[-k] = np.conj(om[k])
    R = a.r[:, None]; T = a.T
    Z = np.zeros((Nr, Nt), complex)
    def asm(m):
        if m is None: return a.assemble(Z, Z, Z, Z)
        ur, ut = steadyom.dth(P[m], a)/R, -steadyom.dxi(P[m], a.dxi)/R
        U1 = ur*np.cos(T) - ut*np.sin(T); U2 = ur*np.sin(T) + ut*np.cos(T)
        return a.assemble(U1, U2, steadyom.dxi(O[m], a.dxi)/R, steadyom.dth(O[m], a))
    a.lam_e = 0.0; a.symbol(); a.border()
    B0 = asm(None)
    Adv = {m: (asm(m) - B0)[:m2, :m2].tocsr() for m in range(-KO, KO+1)}
    # Om column from the residual (k = 0..KO), exact central difference
    h = 1e-4
    Xp = X.copy(); Xp[-2] += h; Xm = X.copy(); Xm[-2] -= h
    dF = (orbit.resid(a, Xp, 0.0, phi) - orbit.resid(a, Xm, 0.0, phi))/(2*h)
    a.nu = 2.0/X[-1].real; a.lam = 1.0/(2*a.nu)
    ks = list(range(-(k0-1), k0))
    # offsets: k=0 block has 2n+1 (drag D), others 2n; then dOm column / phase row last
    off = {}; o = 0
    for k in ks:
        off[k] = o; o += m2 + (1 if k == 0 else 0)
    N = o + 1
    blocks = []
    for k in ks:
        a.lam_e = 1j*k*Om; a.symbol()
        if k == 0: a.border()
        Bk = a.assemble(Z, Z, Z, Z)
        if k != 0: Bk = Bk[:m2, :m2]
        D = (Bk.tolil(), )[0].tocsr()
        Dk = D.copy(); Dk = Dk.tolil(); Dk[:m2, :m2] = Dk[:m2, :m2] + Adv[0]
        blocks.append((off[k], off[k], Dk.tocoo()))
        for m in range(-KO, KO+1):
            if m == 0 or abs(k-m) >= k0: continue
            blocks.append((off[k], off[k-m], Adv[m].tocoo()))
    rows, cols, vals = [], [], []
    for r0, c0, M in blocks:
        rows.append(M.row + r0); cols.append(M.col + c0); vals.append(M.data)
    # dOm column
    for k in range(-min(KO, k0-1), min(KO, k0-1)+1):
        v = dF[m2*abs(k):m2*(abs(k)+1)]
        if k < 0: v = np.conj(v)
        nz = np.nonzero(v)[0]
        rows.append(nz + off[k]); cols.append(np.full(len(nz), N-1)); vals.append(v[nz])
    # phase row Im<phi,om_1> = (phi^H om_1 - phi^T om_-1)/(2i)
    if k0 >= 2:
        rows += [np.full(n, N-1), np.full(n, N-1)]
        cols += [off[1] + n + np.arange(n), off[-1] + n + np.arange(n)]
        vals += [np.conj(phi)/(2j), -phi/(2j)]
    a.lam_e = 0.0; a.symbol(); a.border()
    J = sp.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(N, N))
    J.sum_duplicates(); J.eliminate_zeros()
    # weights
    x1 = a.R*np.cos(a.T); W = (np.sqrt(1+a.R)*np.sqrt(1+a.R-x1)).ravel()
    SX = np.ones(N); SY = np.ones(N)
    for k in ks:
        SX[off[k]:off[k]+n] = 1.0/a.r.repeat(Nt)
        SX[off[k]+n:off[k]+m2] = W if k == 0 else W**2
        wy = W**4; interior = np.zeros((Nr, Nt), bool); interior[1:-1] = True
        SY[off[k]+n:off[k]+m2] = np.where(interior.ravel(), wy, 1.0)
    if verbose:
        print("  build k0=%d: N=%d nnz=%d  (%.1f s)" % (k0, N, J.nnz, time.time()-t0), flush=True)
    return J, SX, SY, off, dF


def check_linearisation(a, X, phi, Om, J, off):
    """Directional-derivative check at k0 = KO+1 against orbit.resid (quadratic => central diff exact)."""
    n = a.n; m2 = 2*n; rng = np.random.default_rng(1)
    d = np.zeros_like(X)
    for k in range(KO+1):
        z = rng.standard_normal(m2) + (1j*rng.standard_normal(m2) if k else 0)
        d[m2*k:m2*(k+1)] = 1e-3*z*np.abs(X[m2*k:m2*(k+1)]).max()
    d[-3] = 0.01; d[-2] = 0.003
    t = 1.0
    G = (orbit.resid(a, X+t*d, 0.0, phi) - orbit.resid(a, X-t*d, 0.0, phi))/(2*t)
    a.nu = 2.0/X[-1].real; a.lam = 1.0/(2*a.nu); a.lam_e = 0.0; a.symbol(); a.border()
    v = np.zeros(J.shape[0], complex)
    for k in range(-KO, KO+1):
        blk = d[m2*abs(k):m2*(abs(k)+1)]
        v[off[k]:off[k]+m2] = blk if k >= 0 else np.conj(blk)
    v[off[0]+m2] = d[-3].real; v[-1] = d[-2].real
    Jv = J @ v; err = 0; sc = 0
    for k in range(0, KO+1):
        e = Jv[off[k]:off[k]+m2] - G[m2*k:m2*(k+1)]
        err = max(err, np.abs(e).max()); sc = max(sc, np.abs(G[m2*k:m2*(k+1)]).max())
    ed = abs(Jv[off[0]+m2] - G[-3])
    return err, sc, ed


def comp(T, lower):
    """comparison matrix <T>: |diag|, -|offdiag|."""
    T = T.tocsr().astype(complex)
    A = abs(T).tocsr()
    d = A.diagonal()
    C = (-A).tolil() if False else (-A)
    C = C.tocsr(); C.setdiag(d)
    return C


def trisolve(T, b, lower):
    return spla.spsolve_triangular(T, b, lower=lower)


def certify(J, SX, SY, est=False):
    t0 = time.time(); N = J.shape[0]
    lu = spla.splu(J.tocsc(), permc_spec='COLAMD', options=dict(SymmetricMode=False))
    tlu = time.time()-t0
    L, Uf = lu.L.tocsr(), lu.U.tocsr()
    pr, pc = lu.perm_r, lu.perm_c        # Pr: row i of J -> row pr[i]; Pc: J[:, pc] columns
    nnzLU = L.nnz + Uf.nnz
    kmax = int(max(np.diff(L.indptr).max(), np.diff(Uf.tocsc().indptr).max(), np.diff(L.tocsc().indptr).max()))
    g = gamc(min(N, 2*kmax + 2))     # entries of LU: inner products of length <= min row(L)/col(U) count
    g_safe = gamc(N)
    CL = comp(L, True); CU = comp(Uf, False)
    aL, aU = abs(L).tocsr(), abs(Uf).tocsr()
    # rounding inflation for the nonnegative triangular solves (no cancellation)
    rowmax = max(np.diff(CL.indptr).max(), np.diff(CU.indptr).max())
    infl = np.exp(2*N*(rowmax+3)*U_*1.01) * (1+gam(N))
    # ||A||_{Y->X}: A = Pc U^-1 L^-1 Pr.  (Pr b)[pr[i]] = b[i]
    b = 1.0/SY
    pb = np.empty(N); pb[pr] = b
    w = trisolve(CL, pb, True); w = trisolve(CU, w, False)
    x = w[pc]                                     # Pc w : (Pc w)[i] = w[pc[i]]
    normA = np.max(SX*x)*infl
    # delta: y = Pc^T S_X^-1 e  -> y[j] = (1/SX)[pc[j]]
    y = np.empty(N); y[pc] = 1.0/SX                  # Pc^T s
    z = aL @ (aU @ y) * (1+gam(rowmax+2))**2
    w = trisolve(CL, z, True); w = trisolve(CU, w, False)
    x = w[pc]
    delta_tight = g*np.max(SX*x)*infl
    delta_safe = g_safe*np.max(SX*x)*infl
    tcert = time.time()-t0-tlu
    out = dict(N=N, nnz=J.nnz, nnzLU=nnzLU, tlu=tlu, tcert=tcert, normA=normA, delta=delta_tight,
               delta_safe=delta_safe, kmax=kmax)
    # growth diagnostics of the comparison bound
    out['maxdiag_ratio'] = float(np.max(np.abs(Uf.diagonal()))/np.min(np.abs(Uf.diagonal())))
    if est:
        # non-rigorous estimate of ||S_X DF^-1 S_Y^-1||_inf = ||(..)^T||_1 via onenormest
        te = time.time()
        def mv(v): return SX*lu.solve(v/SY)
        def rmv(v): return (1/SY)*lu.solve(SX*v, trans='H')
        Op = spla.LinearOperator((N, N), matvec=mv, rmatvec=rmv, dtype=complex)
        OpT = spla.LinearOperator((N, N), matvec=lambda v: np.conj(rmv(np.conj(v))),
                                  rmatvec=lambda v: np.conj(mv(np.conj(v))), dtype=complex)
        out['est_inf'] = spla.onenormest(OpT, t=4)
        out['test'] = time.time()-te
        # defect check: residual of LU on random vector
        v = np.random.default_rng(0).standard_normal(N)
        out['solve_res'] = np.abs(J @ lu.solve(v) - v).max()
    return out


if __name__ == '__main__':
    k0 = int(sys.argv[1]); est = '--est' in sys.argv
    a, X, phi, Om, Re = setup()
    print("ccert k0=%d  grid %dx%d R=%g  orbit Om=%.8f Re=%.4f D=%.6f" % (k0, NR, NT, RN, Om, Re, X[-3].real), flush=True)
    F = orbit.resid(a, X, 0.0, phi)
    print("  orbit residual (field rows + drag) max = %.2e" % np.abs(F[:-2]).max(), flush=True)
    J, SX, SY, off, dF = build(a, X, phi, Om, k0)
    if k0 == KO+1:
        err, sc, ed = check_linearisation(a, X, phi, Om, J, off)
        print("  LINEARISATION CHECK vs orbit.resid: max err %.2e (scale %.2e), drag row err %.2e" % (err, sc, ed), flush=True)
    r = certify(J, SX, SY, est=est)
    print("  N=%d nnz(J)=%d nnz(L+U)=%d  LU %.1f s, bounds %.1f s" % (r['N'], r['nnz'], r['nnzLU'], r['tlu'], r['tcert']), flush=True)
    print("  RIGOROUS (comparison-matrix): ||A||_{Y->X} <= %.4e   delta <= %.3e (gamma_%d)  [N-gamma: %.3e]"
          % (r['normA'], r['delta'], 2*r['kmax']+2, r['delta_safe']), flush=True)
    if r['delta_safe'] < 1:
        print("  => ||DF^-1||_{Y->X} <= %.4e  (rigorous for the FD operator)" % (r['normA']/(1-r['delta_safe'])), flush=True)
    elif r['delta'] < 1:
        print("  => ||DF^-1||_{Y->X} <= %.4e  (with gamma_{2kmax+2})" % (r['normA']/(1-r['delta'])), flush=True)
    else:
        print("  => comparison bound NOT usable (delta >= 1)", flush=True)
    if est:
        print("  ESTIMATE (onenormest, not rigorous): ||DF^-1||_{Y->X} ~ %.4e  (%.1f s)  LU solve res %.1e"
              % (r['est_inf'], r['test'], r['solve_res']), flush=True)
