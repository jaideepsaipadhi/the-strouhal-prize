"""lowk_lib.py -- inter-harmonic coupling analysis for the NK linearisation (36_LOWK_COUPLING.md).

Builds, in the Fix(S) real 'core' layout of spec_pc2 (y_0, (Re z_k, Im z_k) k=1..K), the EXACT harmonic Jacobian A
(spec_pc2.PcCoupled with KEEP_A, LU skipped) plus the 3x3 border (U, V, C of PcHarm), i.e. the bordered Jacobian
    Jb = [[A, pre U], [V post, C]]
and measures spectral radii rho(I - Pb^-1 Jb) for block preconditioners Pb = [[P, pre U],[V post, C]]:
    BJ      P = blockdiag_k A_kk                        (per-harmonic block Jacobi; what 32/33 call 'ρ = 1.97')
    BAND b  P = A restricted to |k - q| <= b (folded harmonic index), solved exactly (block-LU / Schur recursion)
    SGS     one forward + one backward block Gauss-Seidel sweep in k with exact A_kk
    TL      two-level: coarse Galerkin space Z = (low xi-Chebyshev x low phi-Fourier) x (all k <= Kc), dense;
            smoother = BJ (multiplicative, pre+post)
Everything is dense / sandbox size. The pod script rho_k_measure.py uses the same algebra matrix-free.
"""
import os, sys, time, numpy as np, scipy.linalg as sla, scipy.sparse as sp, scipy.sparse.linalg as spla

def setup_path(core_dir=None):
    for p in [core_dir, os.environ.get('SPEC_CORE_DIR'), os.path.dirname(os.path.abspath(__file__))]:
        if p and os.path.exists(os.path.join(p, 'spec_core.py')): sys.path.insert(0, p); return p

def build(S, x, phiref, mode='fixRe'):
    """returns dict(A, U (n x 3), V (3 x n), C, off, sz, pc).  A: exact harmonic Jacobian, core layout, unscaled."""
    import spec_pc, spec_pc2
    spec_pc.PcHarm.WAKE_DEFAULT = True
    real_lu = spec_pc2.sla.lu_factor; ob = spec_pc2.PcCoupled._build_core
    def nb(self, *a):
        spec_pc2.sla.lu_factor = lambda A, **k: None          # keep A, skip the dense LU
        try: ob(self, *a)
        finally: spec_pc2.sla.lu_factor = real_lu
    spec_pc2.PcCoupled._build_core = nb
    spec_pc2.PcCoupled.KEEP_A = True
    orig_binv = spec_pc2.PcCoupled._binv
    spec_pc2.PcCoupled._binv = lambda self, rf: np.zeros_like(rf)   # border W not needed here
    try:
        pc = spec_pc2.PcCoupled(S, None, x, mode, 0.0, phiref, 50.0, verbose=False)
    finally:
        spec_pc2.PcCoupled._build_core = ob; spec_pc2.PcCoupled._binv = orig_binv
    A = np.ascontiguousarray(pc.A_raw); del pc.A_raw
    K = pc.Kc; off = [pc.coff[k] for k in range(K+1)]; sz = [(2 if k else 1)*2*pc.cm[k] for k in range(K+1)]
    n = A.shape[0]; nf = pc.nf; NT, Nx, Np = S.NT, S.Nx, S.Np; mm = Nx*Np; kl = list(S.kt)
    def pre(r):                                               # full row vector (2 nf) -> core
        rG = np.fft.fft(r[:nf].reshape(NT, mm), axis=0); rF = np.fft.fft(r[nf:].reshape(NT, mm), axis=0); b = np.zeros(n)
        for k in range(K+1):
            q = kl.index(k); v = pc._Q(k).T @ np.concatenate([rG[q], rF[q]]); o = off[k]; d = len(v)
            b[o:o+d] = v.real
            if k: b[o+d:o+2*d] = v.imag
        return b
    Uc = np.stack([pre(pc.U[:, c]) for c in range(3)], 1)
    Vc = np.zeros((3, n)); tt = np.arange(NT)
    for i in range(3):
        vp = pc.V[i, :nf].reshape(NT, mm); vo = pc.V[i, nf:].reshape(NT, mm)
        for k in range(K+1):
            e = np.exp(2j*np.pi*k*tt/NT)/NT
            w = np.concatenate([e @ vp, e @ vo]); c = np.asarray(pc._Q(k).T @ w).ravel()    # w . Q v  (Q real)
            o = off[k]; d = len(c)
            if k == 0: Vc[i, o:o+d] = c.real
            else: Vc[i, o:o+d] = 2*c.real; Vc[i, o+d:o+2*d] = -2*c.imag
    def post(y):
        zG = np.zeros((NT, mm), complex); zF = np.zeros((NT, mm), complex)
        for k in range(K+1):
            o = off[k]; d = 2*pc.cm[k]; v = y[o:o+d] + (1j*y[o+d:o+2*d] if k else 0); z = pc._Q(k) @ v
            q = kl.index(k); zG[q], zF[q] = z[:mm], z[mm:]
            if k: qn = kl.index(-k); zG[qn], zF[qn] = np.conj(z[:mm]), np.conj(z[mm:])
        return np.concatenate([np.real(np.fft.ifft(zG, axis=0)).ravel(), np.real(np.fft.ifft(zF, axis=0)).ravel()])
    return dict(A=A, U=Uc, V=Vc, C=pc.C, off=off, sz=sz, pc=pc, pre=pre, post=post, n=n, K=K)

def bordered(D):
    A, U, V, C = D['A'], D['U'], D['V'], D['C']
    return np.block([[A, U], [V, C]])

class BlockSolver:
    """exact solve with the block-banded part of A (folded harmonic index, half-bandwidth b; b = 0: block Jacobi),
    bordered with U, V, C by a 3x3 Schur complement.  Sandbox: sparse LU of the banded matrix == block-LU recursion."""
    def __init__(self, D, b, klo=0):
        A, off, sz, K = D['A'], D['off'], D['sz'], D['K']; n = D['n']
        rows, cols = [], []
        M = np.zeros_like(A) if b >= 0 else None
        for k in range(K+1):
            for q in range(K+1):
                if abs(k-q) <= b or (k < klo and q < klo):
                    sk = slice(off[k], off[k]+sz[k]); sq = slice(off[q], off[q]+sz[q]); M[sk, sq] = A[sk, sq]
        self.lu = spla.splu(sp.csc_matrix(M)); del M
        U, V, C = D['U'], D['V'], D['C']
        self.W = self.lu.solve(U); self.Sc = C - V @ self.W; self.V = V; self.n = n
    def solve(self, r):
        n = self.n; z = self.lu.solve(r[:n]); s = np.linalg.solve(self.Sc, r[n:] - self.V @ z)
        return np.concatenate([z - self.W @ s, s])

def rho(Jb, Psolve, nev=3, tol=1e-4):
    """largest |eig| of E = I - P^-1 J  (ARPACK)."""
    N = Jb.shape[0]
    E = spla.LinearOperator((N, N), matvec=lambda v: v - Psolve(Jb @ v), dtype=float)
    ev = spla.eigs(E, k=nev, which='LM', tol=tol, maxiter=4000, return_eigenvectors=False)
    return np.sort(np.abs(ev))[::-1]

def sgs_E(D, Jb, BJ):
    """E_SGS v = one forward + one backward block-GS sweep error propagation, bordered (border rows solved with BJ's Schur)."""
    A, off, sz, K = D['A'], D['off'], D['sz'], D['K']; n = D['n']
    lus = [sla.lu_factor(A[off[k]:off[k]+sz[k], off[k]:off[k]+sz[k]]) for k in range(K+1)]
    def sweep(e, order):          # error e (bordered); solve P e_new = ..., i.e. relaxation on J e = 0
        e = e.copy()
        for k in order:
            s = slice(off[k], off[k]+sz[k]); r = -(Jb[s] @ e)
            e[s] += sla.lu_solve(lus[k], r)
        # border unknowns: exact update of the 3 scalars given fields
        r3 = -(Jb[n:] @ e); e[n:] += np.linalg.solve(Jb[n:, n:], r3)
        return e
    ks = list(range(K+1))
    N = Jb.shape[0]
    return spla.LinearOperator((N, N), matvec=lambda v: sweep(sweep(v, ks), ks[::-1]), dtype=float)

def coarse_basis(D, S, nxi, mphi, Kc):
    """Z (n x nc): per k <= Kc, per field, Chebyshev T_0..T_{nxi-1}(s) x parity Fourier modes |m| <= mphi, orthonormalised
    in the core (nodal) inner product.  Real layout: separate real/imag copies for k >= 1."""
    pc = D['pc']; off, sz, n = D['off'], D['sz'], D['n']; Nx, Np = S.Nx, S.Np
    s = np.cos(np.pi*np.arange(Nx)/(Nx-1)); ph = 2*np.pi*np.arange(Np)/Np
    cols = []
    for k in range(Kc+1):
        sg = -(-1)**(k % 2); Q = pc._Q(k); dk = Q.shape[1]
        for f in range(2):
            for a in range(nxi):
                Ta = np.cos(a*np.arccos(s))
                for mm_ in range(0, mphi+1):
                    ang = np.cos(mm_*ph) if sg == 1 else np.sin(mm_*ph)
                    if sg == -1 and mm_ == 0: continue
                    g = np.zeros(2*Nx*Np); g[f*Nx*Np:(f+1)*Nx*Np] = np.outer(Ta, ang).ravel()
                    v = Q.T @ g
                    for part in ((0,) if k == 0 else (0, 1)):
                        c = np.zeros(n); c[off[k]+part*dk: off[k]+part*dk+dk] = v; cols.append(c)
    Z = np.array(cols).T
    Z, _ = np.linalg.qr(Z)
    return Z

def twolevel_E(D, Jb, BJ, Z, post_smooth=True):
    n = D['n']; N = Jb.shape[0]
    Zb = np.zeros((N, Z.shape[1]+3)); Zb[:n, :Z.shape[1]] = Z; Zb[n:, Z.shape[1]:] = np.eye(3)
    Ac = Zb.T @ Jb @ Zb; luc = sla.lu_factor(Ac)
    def cc(e): return e - Zb @ sla.lu_solve(luc, Zb.T @ (Jb @ e))
    def sm(e): return e - BJ.solve(Jb @ e)
    f = (lambda e: sm(cc(sm(e)))) if post_smooth else (lambda e: sm(cc(e)))
    return spla.LinearOperator((N, N), matvec=f, dtype=float), Zb.shape[1]

def rhoE(E, nev=3, tol=1e-4):
    ev = spla.eigs(E, k=nev, which='LM', tol=tol, maxiter=4000, return_eigenvectors=False)
    return np.sort(np.abs(ev))[::-1]

def block_smin(D, k, nsv=4):
    """smallest singular values of the row/col-equilibrated diagonal block A_kk (condition diagnostic)."""
    A, off, sz = D['A'], D['off'], D['sz']; B = A[off[k]:off[k]+sz[k], off[k]:off[k]+sz[k]].copy()
    r = 1/np.abs(B).max(1); B *= r[:, None]; c = 1/np.abs(B).max(0); B *= c[None]
    s = np.linalg.svd(B, compute_uv=False); return s[-nsv:][::-1], s[0]

def deflation_E(D, Jb, BJ, m, extra=None):
    """two-level with a SPECTRAL coarse space: Z = real basis of the m dominant eigenvectors of E_BJ = I - BJ^-1 Jb
    (plus optional extra columns), Galerkin (Z^T Jb Z), BJ pre+post smoothing."""
    N = Jb.shape[0]
    E = spla.LinearOperator((N, N), matvec=lambda v: v - BJ.solve(Jb @ v), dtype=float)
    w, V = spla.eigs(E, k=m, which='LM', tol=1e-6, maxiter=5000)
    Zr = np.concatenate([V.real, V.imag], 1)
    if extra is not None: Zr = np.concatenate([Zr, extra], 1)
    Zb, sv, _ = np.linalg.svd(Zr, full_matrices=False); Zb = Zb[:, sv > 1e-8*sv[0]]
    Ac = Zb.T @ Jb @ Zb; luc = sla.lu_factor(Ac)
    cc = lambda e: e - Zb @ sla.lu_solve(luc, Zb.T @ (Jb @ e)); sm = lambda e: e - BJ.solve(Jb @ e)
    return spla.LinearOperator((N, N), matvec=lambda e: sm(cc(sm(e))), dtype=float), Zb.shape[1], np.abs(w)

def svd_coarse(D, r, Kc, side='right'):
    """block-local coarse space: for k <= Kc the r smallest right singular vectors of the equilibrated A_kk
    (mapped back to unscaled variables), embedded in block k.  Returns bordered-size-free Z (n x r(Kc+1))."""
    A, off, sz, n = D['A'], D['off'], D['sz'], D['n']; cols = []
    for k in range(Kc+1):
        B = A[off[k]:off[k]+sz[k], off[k]:off[k]+sz[k]].copy()
        rr = 1/np.abs(B).max(1); B *= rr[:, None]; c = 1/np.abs(B).max(0); B *= c[None]
        U_, s, Vt = np.linalg.svd(B)
        for i in range(1, r+1):
            z = np.zeros(n); z[off[k]:off[k]+sz[k]] = c*Vt[-i]; cols.append(z/np.linalg.norm(z))
    return np.array(cols).T

def galerkin_E(D, Jb, BJ, Z):
    N = Jb.shape[0]; n = D['n']
    Zr = np.zeros((N, Z.shape[1]+3)); Zr[:n, :Z.shape[1]] = Z; Zr[n:, Z.shape[1]:] = np.eye(3)
    Zb, sv, _ = np.linalg.svd(Zr, full_matrices=False); Zb = Zb[:, sv > 1e-10*sv[0]]
    luc = sla.lu_factor(Zb.T @ Jb @ Zb)
    cc = lambda e: e - Zb @ sla.lu_solve(luc, Zb.T @ (Jb @ e)); sm = lambda e: e - BJ.solve(Jb @ e)
    return spla.LinearOperator((N, N), matvec=lambda e: sm(cc(sm(e))), dtype=float), Zb.shape[1]

def svd_pg(D, r, Kc):
    """block-local Petrov-Galerkin coarse pair (W, Z): r smallest singular triplets of equilibrated A_kk, k <= Kc."""
    A, off, sz, n = D['A'], D['off'], D['sz'], D['n']; Zs, Ws, sig = [], [], []
    for k in range(Kc+1):
        B = A[off[k]:off[k]+sz[k], off[k]:off[k]+sz[k]].copy()
        rr = 1/np.abs(B).max(1); B *= rr[:, None]; c = 1/np.abs(B).max(0); B *= c[None]
        U_, s, Vt = np.linalg.svd(B)
        for i in range(1, r+1):
            z = np.zeros(n); z[off[k]:off[k]+sz[k]] = c*Vt[-i]; Zs.append(z)
            w = np.zeros(n); w[off[k]:off[k]+sz[k]] = rr*U_[:, -i]; Ws.append(w); sig.append((k, s[-i]))
    return np.array(Ws).T, np.array(Zs).T, sig

def pg_E(D, Jb, BJ, W, Z, post=True):
    N = Jb.shape[0]; n = D['n']; m = Z.shape[1]
    Zb = np.zeros((N, m+3)); Zb[:n, :m] = Z; Zb[n:, m:] = np.eye(3)
    Wb = np.zeros((N, m+3)); Wb[:n, :m] = W; Wb[n:, m:] = np.eye(3)
    luc = sla.lu_factor(Wb.T @ Jb @ Zb)
    cc = lambda e: e - Zb @ sla.lu_solve(luc, Wb.T @ (Jb @ e)); sm = lambda e: e - BJ.solve(Jb @ e)
    f = (lambda e: sm(cc(sm(e)))) if post else (lambda e: cc(sm(e)))
    return spla.LinearOperator((N, N), matvec=f, dtype=float), m

def spectral_Z(D, Jb, BJ, m):
    N = Jb.shape[0]
    E = spla.LinearOperator((N, N), matvec=lambda v: v - BJ.solve(Jb @ v), dtype=float)
    w, V = spla.eigs(E, k=m, which='LM', tol=1e-6, maxiter=5000)
    Zr = np.concatenate([V.real, V.imag], 1); Zb, sv, _ = np.linalg.svd(Zr, full_matrices=False)
    return Zb[:, sv > 1e-8*sv[0]], np.abs(w)

def dense_E1(D, Jb, BJ, Zb):
    """E1 = (I - M J)(I - Zb (Zb^T J Zb)^-1 Zb^T J), bordered, as a dense matrix (sandbox only)."""
    N = Jb.shape[0]; luc = sla.lu_factor(Zb.T @ Jb @ Zb)
    X = np.eye(N) - Zb @ sla.lu_solve(luc, Zb.T @ Jb)
    JX = Jb @ X
    MJX = np.column_stack([BJ.solve(JX[:, i]) for i in range(N)])
    return X - MJX

class BlockSolverC(BlockSolver):
    """block Jacobi with the TRUE complex per-harmonic block L_k (drops the z_{-k} (j = 2k) coupling folded into the real block)."""
    def __init__(self, D):
        A, off, sz, K, n = D['A'], D['off'], D['sz'], D['K'], D['n']; M = np.zeros_like(A)
        for k in range(K+1):
            s = slice(off[k], off[k]+sz[k]); B = A[s, s]
            if k:
                d = sz[k]//2; A11, A12, A21, A22 = B[:d, :d], B[:d, d:], B[d:, :d], B[d:, d:]
                R_ = (A11 + A22)/2; I_ = (A21 - A12)/2; B = np.block([[R_, -I_], [I_, R_]])
            M[s, s] = B
        self.lu = spla.splu(sp.csc_matrix(M)); del M
        U, V, C = D['U'], D['V'], D['C']; self.W = self.lu.solve(U); self.Sc = C - V @ self.W; self.V = V; self.n = n
