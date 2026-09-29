"""phase_: bordered vs unbordered ladder Jacobian on the old FD orbit (Re=50, 64x32, R=100, K=3).
Complex-linear formulation over k=-K..K (as ccert.build), own copy. Reports sigma_min, near-kernel vs d_t x."""
import sys, time, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla
import omann, orbit, steadyom
NR, NT, RN, KO, AM = 64, 32, 100.0, 3, 0.75
X = np.load('orbit_Re50_64x32_R100_K3.npy'); phi = np.load('orbit_Re50_phi_64x32_R100.npy')
Re = X[-1].real; Om = X[-2].real
a = omann.Ann(NR, NT, RN, 2.0/Re, 0.0, a=AM); orbit.K = KO
n = a.n; m2 = 2*n
F = orbit.resid(a, X, np.vdot(phi, X[3*n:4*n]).real, phi)
print("orbit: Re=%.4f Om=%.6f D=%.6f  |F| field+drag = %.2e  Im<phi,om1> = %.2e" % (Re, Om, X[-3].real, np.abs(F[:-2]).max(), np.vdot(phi, X[3*n:4*n]).imag), flush=True)
def build(k0):
    P = {0: X[:n].reshape(NR, NT)}; O = {0: X[n:m2].reshape(NR, NT)}
    for k in range(1, KO+1):
        P[k] = X[m2*k:m2*k+n].reshape(NR, NT); O[k] = X[m2*k+n:m2*(k+1)].reshape(NR, NT)
        P[-k] = np.conj(P[k]); O[-k] = np.conj(O[k])
    R = a.r[:, None]; T = a.T; Z = np.zeros((NR, NT), complex)
    def asm(m):
        if m is None: return a.assemble(Z, Z, Z, Z)
        ur, ut = steadyom.dth(P[m], a)/R, -steadyom.dxi(P[m], a.dxi)/R
        return a.assemble(ur*np.cos(T)-ut*np.sin(T), ur*np.sin(T)+ut*np.cos(T), steadyom.dxi(O[m], a.dxi)/R, steadyom.dth(O[m], a))
    a.lam_e = 0.0; a.symbol(); a.border(); B0 = asm(None)
    Adv = {m: (asm(m)-B0)[:m2, :m2].tocsr() for m in range(-KO, KO+1)}
    h = 1e-4; Xp = X.copy(); Xp[-2] += h; Xm = X.copy(); Xm[-2] -= h
    dF = (orbit.resid(a, Xp, 0.0, phi) - orbit.resid(a, Xm, 0.0, phi))/(2*h)
    a.nu = 2.0/Re; a.lam = 1.0/(2*a.nu)
    ks = list(range(-(k0-1), k0)); off = {}; o = 0
    for k in ks: off[k] = o; o += m2 + (1 if k == 0 else 0)
    N = o + 1; rows, cols, vals = [], [], []
    def add(r0, c0, M): M = M.tocoo(); rows.append(M.row+r0); cols.append(M.col+c0); vals.append(M.data)
    for k in ks:
        a.lam_e = 1j*k*Om; a.symbol()
        if k == 0: a.border()
        Bk = a.assemble(Z, Z, Z, Z)
        if k != 0: Bk = Bk[:m2, :m2]
        Bk = Bk.tolil(); Bk[:m2, :m2] = Bk[:m2, :m2] + Adv[0]; add(off[k], off[k], Bk)
        for m in range(-KO, KO+1):
            if m != 0 and abs(k-m) < k0: add(off[k], off[k-m], Adv[m])
    for k in ks:
        v = dF[m2*abs(k):m2*(abs(k)+1)]; v = np.conj(v) if k < 0 else v; nz = np.nonzero(v)[0]
        rows.append(nz+off[k]); cols.append(np.full(len(nz), N-1)); vals.append(v[nz])
    rows += [np.full(n, N-1)]*2; cols += [off[1]+n+np.arange(n), off[-1]+n+np.arange(n)]
    vals += [np.conj(phi)/(2j), -phi/(2j)]
    a.lam_e = 0.0; a.symbol(); a.border()
    J = sp.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(N, N))
    J.sum_duplicates()
    # d_t x in this layout
    t = np.zeros(N, complex)
    for k in ks:
        kk = abs(k); w = X[m2*kk:m2*(kk+1)]; w = np.conj(w) if k < 0 else w
        t[off[k]:off[k]+m2] = 1j*k*Om*w
    return J, t, N
def smin(A, label):
    t0 = time.time(); lu = spla.splu(A.tocsc())
    N = A.shape[0]
    op = spla.LinearOperator((N, N), matvec=lambda v: lu.solve(np.asarray(v).ravel()),
                             rmatvec=lambda v: lu.solve(np.asarray(v).ravel(), trans='H'), dtype=complex)
    s = spla.svds(op, k=3, which='LM', return_singular_vectors=False, tol=1e-8, maxiter=2000)
    s = np.sort(1.0/s)
    sl = spla.svds(A, k=1, which='LM', return_singular_vectors=False, tol=1e-6)[0]
    print("  %-34s N=%d  sigma_min..: %s   sigma_max=%.3e  (%.0fs)" % (label, N, "  ".join("%.3e" % x for x in s), sl, time.time()-t0), flush=True)
    return lu
for k0 in [int(x) for x in sys.argv[1:]] or [2, 3, 4]:
    J, t, N = build(k0)
    Ju = J[:-1, :-1]; tu = t[:-1]
    print("k0=%d (harmonics |k|<=%d)%s" % (k0, k0-1, "  [full orbit ladder]" if k0 == KO+1 else "  [truncated: orbit not a solution of this ladder]"), flush=True)
    print("  |J_unb d_t x|/|d_t x| = %.3e   (|J_unb|*|d_t x| scale: rel %.3e)" % (np.linalg.norm(Ju@tu)/np.linalg.norm(tu),
          np.linalg.norm(Ju@tu)/(spla.norm(Ju, 1)*np.linalg.norm(tu))), flush=True)
    lu = smin(Ju, "UNBORDERED (Om fixed, no phase)")
    # near-kernel vector alignment
    v = lu.solve(np.random.default_rng(0).standard_normal(N-1)+0j)
    for _ in range(3): v = lu.solve(v/np.linalg.norm(v))
    v /= np.linalg.norm(v); print("  inverse-iter vector vs d_t x: |cos| = %.6f" % (abs(np.vdot(tu, v))/np.linalg.norm(tu)), flush=True)
    smin(J, "BORDERED (+Om col, +Im<phi,om1> row)")
    print("  phase row applied to d_t x: %.3e (must be nonzero for transversality); |phi^H om_1| = %.3e" %
          (abs(J[-1, :] @ t)[0] if hasattr(J[-1,:]@t,'__len__') else abs(J[-1, :] @ t), abs(np.vdot(phi, X[3*n:4*n]))), flush=True)
