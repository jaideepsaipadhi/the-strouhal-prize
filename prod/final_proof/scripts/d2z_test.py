"""57_D2_Z0: affordable certifiable Z0 for the low-k harmonic coupling.  Sandbox, dense.
usage: SPEC_CORE_DIR=<rdeal-patched core> [R1=0.044] python3 d2z_test.py N K [m=16] [routes=a,h,c]
Routes
  a : A := (P L U)^-1, the EXACT inverse of the float LU factors of the full coupled bordered Jacobian J (k <= K).
      I - A J = A (PLU - J) = U^-1 L^-1 P^T R,  |R| <= |fl(PLU - J)|(1+u) + g_n |L||U|  (Higham 9.3; any summation order).
      Rigorous O(nnz) certificate:  |U^-1| <= <U>^-1, |L^-1| <= <L>^-1 (comparison M-matrices of triangular factors), so
        Z0 <= || <U>^-1 <L>^-1 P^T |R| ||_X      -- K+1 pairs of triangular solves with POSITIVE right-hand sides, no n^2 work.
      Also reports the float value ||I - inv(J)J||_X (what certinv would certify) and the comparison growth.
  h : hybrid: exact coupled solve for k <= kc (+ border), per-harmonic blocks above; E = I - A J one step.
  c : DEF with least-squares coarse correction; one-step norms in X, Perron (best diagonal), and the J-frame.
X-proxy as d2p_measure (w_k = 1+k, W^2 = (1+|x|)(1+|x|-x1))."""
import sys, os, time, numpy as np, scipy.linalg as sla, scipy.sparse.linalg as spla
HERE = os.path.dirname(os.path.abspath(__file__)); CORE = os.environ['SPEC_CORE_DIR']
sys.path.insert(0, CORE); sys.path.insert(1, HERE)
import spec_core, spec_newton as SN; assert spec_core.Spec.RDEALIAS, 'core not rdeal-patched'
import lowk_lib as L
N, K = int(sys.argv[1]), int(sys.argv[2]); m = int(sys.argv[3]) if len(sys.argv) > 3 else 16
routes = (sys.argv[4] if len(sys.argv) > 4 else 'a,h,c').split(',')
S0 = spec_core.Spec(24, 25, 2); S = spec_core.Spec(N, N+1, K)
for s in (S0, S): s.set_conj(on=False); s.RING_S = 1.0; s.WAKE_S = 1.0; s.set_wake(True)
x = spec_core.prolong(S0, np.load(os.environ.get('ORB', '/root/cyl/prod/orbit65_N24_Np25_K2.npy')), S)
R1 = float(os.environ.get('R1', 0))
if R1 > 0:   # identical synthetic state to d2p_measure / lowk_test
    p_, o_, Dg, Om, Re = S.unpack(x); Hp, Ho = np.fft.fft(p_, axis=0)/S.NT, np.fft.fft(o_, axis=0)/S.NT; kl = list(S.kt)
    mx = lambda h: np.abs(h).max(); w0 = mx(Ho[0]); sh = {1: (Hp[1]/mx(Ho[1]), Ho[1]/mx(Ho[1])), 0: (Hp[2]/mx(Ho[2]), Ho[2]/mx(Ho[2]))}
    for k in range(1, K+1):
        amp = R1*w0*(1 if k == 1 else 0.45**(k-2)); fp, fo = sh[k % 2]; e = np.exp(1j*0.7*k)
        for H, f in ((Hp, fp), (Ho, fo)): H[kl.index(k)] = amp*f*e; H[kl.index(-k)] = np.conj(amp*f*e)
    x = S.pack(np.real(np.fft.ifft(Hp*S.NT, axis=0)), np.real(np.fft.ifft(Ho*S.NT, axis=0)), Dg, Om, 65.0)
x = SN.S_proj(S, x); o = S.unpack(x)[1]; Ho = np.fft.fft(o, axis=0)/S.NT; w1 = Ho[1]; rv = (-np.arange(S.Np)) % S.Np
w1 = 0.5*(w1 + w1[:, rv]); ph = (w1/np.vdot(w1, w1).real).ravel()
t0 = time.time(); D = L.build(S, x, ph); Jb = L.bordered(D); n = D['n']; Nn = n+3; off, sz = D['off'], D['sz']
print("N%d K%d state=%s  Nn=%d  build %.0fs" % (N, K, 'syn r1=%.3f' % R1 if R1 else 'raw', Nn, time.time()-t0), flush=True)
# ---- X-proxy metadata (as d2p_measure) ----
pc = D['pc']; kof = np.zeros(Nn, int); Wv = np.ones(Nn); M_ = (S.Np-1)//2
for k in range(K+1):
    sg = -(-1)**(k % 2); per = (1 if sg == 1 else 0) + M_; cm = pc.cm[k]
    for part in ((0,) if k == 0 else (0, 1)):
        base = off[k] + part*2*cm
        for f in range(2):
            for i in range(S.Nx):
                sl = slice(base + f*cm + i*per, base + f*cm + (i+1)*per); kof[sl] = k
                r = S.r[i]; js = np.arange(0 if sg == 1 else 1, M_+1); Wv[sl] = np.sqrt((1+r)*(1+r-r*np.cos(S.phi[js])))
wk = np.array([1.0+kk for kk in range(K+1)])
blocks = [np.where(kof == k)[0] for k in range(K+1)]; blocks[0] = np.r_[blocks[0], np.arange(n, Nn)]
kof[n:] = 0
def Xnorm_abs(B):
    """X-induced norm of a NONNEGATIVE matrix B (entrywise majorant): max_q w_q^-1 sum_k w_k max_{i in k} W_i (B 1_q/W)_i."""
    best = 0.0
    for q, bq in enumerate(blocks):
        v = B[:, bq] @ (1/Wv[bq]); v = v*Wv
        best = max(best, sum(wk[k]*v[bk].max() for k, bk in enumerate(blocks))/wk[q])
    return best
Xnorm = lambda A: Xnorm_abs(np.abs(A))
def perron(A, it=800):
    B = np.abs(A); v = np.ones(B.shape[0])
    for _ in range(it): u = B @ v; v = u/u.max() + 1e-9
    return (B @ v / v).max()
def bmaj(E):
    Bw = np.abs(E)*Wv[:, None]/Wv[None, :]
    Mb = np.array([[wk[k]/wk[q]*Bw[np.ix_(bk, bq)].sum(1).max() for q, bq in enumerate(blocks)] for k, bk in enumerate(blocks)])
    return np.abs(np.linalg.eigvals(Mb)).max(), Mb.sum(0).max()
u = 2.0**-53
Ji = np.linalg.inv(Jb)
print("  ||J^-1||_X = %.3e   ||J||_X = %.3e   cond_X = %.2e" % (Xnorm(Ji), Xnorm(Jb), Xnorm(Ji)*Xnorm(Jb)), flush=True)

if 'a' in routes:
    t = time.time(); P, Lf, Uf = sla.lu(Jb)                                   # Jb ~ P L U
    PLU = P @ (Lf @ Uf); Rf = np.abs(PLU - Jb)
    g = (Nn+2)*u/(1-(Nn+2)*u)
    Rb = (Rf*(1+u) + g*(P @ (np.abs(Lf) @ np.abs(Uf))))*(1+4*Nn*u)             # entrywise bound on |PLU - J|  (fl products: dense GEMM)
    cU = -np.abs(Uf); np.fill_diagonal(cU, np.abs(np.diag(Uf)))                # comparison matrices
    cL = -np.abs(Lf); np.fill_diagonal(cL, 1.0)
    # B = <U>^-1 <L>^-1 P^T Rb  (entrywise >= |A R|); only B @ (1_q/W) is needed -> K+1 triangular solve pairs
    best = 0.0; blkv = []
    for q, bq in enumerate(blocks):
        v = Rb[:, bq] @ (1/Wv[bq]); v = P.T @ v
        v = sla.solve_triangular(cL, v, lower=True, unit_diagonal=True); v = sla.solve_triangular(cU, v)
        v = v*Wv; col = sum(wk[k]*v[bk].max() for k, bk in enumerate(blocks))/wk[q]; best = max(best, col)
    # growth diagnostics: comparison inverse vs true inverse (2-norm-free: X-induced on all-ones)
    one = np.ones(Nn)
    gc = sla.solve_triangular(cU, sla.solve_triangular(cL, one, lower=True, unit_diagonal=True)).max()
    gt = np.abs(Ji).sum(1).max()
    Ef = np.eye(Nn) - np.linalg.solve(Uf, np.linalg.solve(Lf, P.T @ Jb))
    print("[a] coupled LU:  ||R||bound_X=%.2e   RIGOROUS-shape Z0 <= ||<U>^-1<L>^-1|R| ||_X = %.3e   float ||I-AJ||_X = %.2e" % (
        Xnorm_abs(Rb), best, Xnorm(Ef)), flush=True)
    print("    growth: ||<U>^-1<L>^-1||_inf = %.2e  vs ||J^-1||_inf = %.2e  (ratio %.1e);  max|L|=%.2f  %.0fs" % (gc, gt, gc/gt, np.abs(Lf).max(), time.time()-t), flush=True)
    # certinv-type (row-wise n^2) bound on the same A for comparison: float E plus rounding of the residual rows
    Y = np.linalg.inv(Jb)
    print("    certinv-shape (all rows): ||I - Yhat J||_X float = %.2e" % Xnorm(np.eye(Nn) - Y @ Jb), flush=True)

if 'r' in routes:
    # route (a) certified exactly as certinv does it, but with the X-proxy block norm read off the same rows (no extra solves):
    #   A := Yhat (float rows y_i ~ J^-T e_i),  |I - A J| <= T := |fl(I - Y^T J)|(1+u) + 2 gamma_p |Y^T||J|   (certinv error model)
    #   Z0^cc = ||I - A J||_X <= ||T||_X ,  ||A||_X <= || |Y^T| ||_X ,  ||J^-1||_X <= ||A||_X / (1 - Z0)
    import certinv as C
    t = time.time(); lu = sla.lu_factor(Jb.T); Yt = sla.lu_solve(lu, np.eye(Nn))          # columns y_i  -> A = Yt.T
    A = Yt.T; p_ = Nn
    T = np.abs(np.eye(Nn) - A @ Jb) + 2*C.gam(p_)*(np.abs(A) @ np.abs(Jb))
    up = (1 + u)**(2*Nn + 16)
    z0 = Xnorm_abs(T)*up; al = Xnorm_abs(np.abs(A))*up
    wv = 1/(wk[kof]*Wv)                                                                      # certinv weights: ||x||_w <= ||x||_X <= (K+1)||x||_w
    cw = C.certify(Jb, w=wv, fac='dense', chunk=256)
    print("[r] certified coupled inverse (N%d K%d, n=%d): Z0^cc = ||I-AJ||_X <= %.2e   ||A||_X <= %.4e   ||J^-1||_X <= %.4e  (float %.4e, ratio %.6f)  %.0fs" % (
        N, K, Nn, z0, al, al/(1-z0), Xnorm(Ji), al/(1-z0)/Xnorm(Ji), time.time()-t), flush=True)
    print("    certinv.py (weighted-inf, w=1/(w_k W)): delta=%.2e  inv_bound=%.4e  -> X bound (K+1)x = %.3e  (loss vs direct X %.1fx)  t=%.1fs" % (
        cw['delta'], cw['inv_bound'], (K+1)*cw['inv_bound'], (K+1)*cw['inv_bound']/(al/(1-z0)), cw['t_cert']+cw['t_factor']), flush=True)

if 'h' in routes:
    for kc in range(-1, K+1):
        Pb = Jb.copy(); lo = [k for k in range(K+1) if k <= kc]
        for k in range(K+1):
            for q in range(K+1):
                if k != q and not (k in lo and q in lo): Pb[off[k]:off[k]+sz[k], off[q]:off[q]+sz[q]] = 0
        hi = [k for k in range(K+1) if k > kc]
        Pa = Pb.copy()                                   # 'arrow' (b): low core rows/cols exact both ways (Schur), high-high block-diag
        Pg = Pb.copy()                                   # block Gauss-Seidel: lower block-triangular in the partition {<=kc}, kc+1, .., K
        for k in range(K+1):
            for q in range(K+1):
                sk = slice(off[k], off[k]+sz[k]); sq = slice(off[q], off[q]+sz[q])
                if (k in lo) != (q in lo): Pa[sk, sq] = Jb[sk, sq]
                if q < k and not (k in lo and q in lo): Pg[sk, sq] = Jb[sk, sq]
        if kc >= 0:
            for (P_, nm_) in ((Pa, 'arrow/Schur'), (Pg, 'blockGS')):
                E_ = np.eye(Nn) - np.linalg.solve(P_, Jb); E2_ = E_ @ E_
                print("[b] kc=%2d %-11s rho(E)=%.3f  ||E||_X=%.2e  ||E^2||_X=%.2e ||E^4||_X=%.2e Perron=%.2e" % (kc, nm_, np.abs(np.linalg.eigvals(E_)).max(),
                      Xnorm(E_), Xnorm(E2_), Xnorm(E2_ @ E2_), perron(E_)), flush=True)
        E = np.eye(Nn) - np.linalg.solve(Pb, Jb)
        rb, cs = bmaj(E); E2 = E @ E
        print("[h] kc=%2d  rho(E)=%.3f  ||E||_X=%.2e  ||E^2||_X=%.2e  ||E^4||_X=%.2e  Perron(best diag)=%.2e  blockmaj rho=%.2e colsum=%.2e" % (
            kc, np.abs(np.linalg.eigvals(E)).max(), Xnorm(E), Xnorm(E2), Xnorm(E2 @ E2), perron(E), rb, cs), flush=True)

if 'c' in routes:
    BJ = L.BlockSolver(D, 0)
    Pb = Jb.copy()
    for k in range(K+1):
        for q in range(K+1):
            if k != q: Pb[off[k]:off[k]+sz[k], off[q]:off[q]+sz[q]] = 0
    G = np.eye(Nn) - np.linalg.solve(Pb, Jb)
    Eb = spla.LinearOperator((Nn, Nn), matvec=lambda v: v - BJ.solve(Jb @ v), dtype=float)
    w, V = spla.eigs(Eb, k=m, which='LM', tol=1e-6, maxiter=5000); Zr = np.concatenate([V.real, V.imag], 1)
    Zb, sv, _ = np.linalg.svd(Zr, full_matrices=False); Zb = Zb[:, sv > 1e-8*sv[0]]
    JZ = Jb @ Zb; PiL = Zb @ np.linalg.lstsq(JZ, Jb, rcond=None)[0]
    Pi = Zb @ np.linalg.solve(Zb.T @ JZ, Zb.T @ Jb)
    for nm, Pj in (('Galerkin', Pi), ('LSQ', PiL)):
        E = G @ (np.eye(Nn) - Pj) @ G; Er = Jb @ E @ Ji
        # coarse-tailored norm: ||v||_c = ||(I-Pj)v||_X + ||Pj v||_X / theta : E maps into range(G) ; best theta scan
        print("[c] %-8s rho=%.3f  ||E||_X=%.2e  Perron(best diag)=%.2e  J-frame ||JEJ^-1||_X=%.2e ||.||_2=%.2e  ||E^2||_X=%.2e" % (
            nm, np.abs(np.linalg.eigvals(E)).max(), Xnorm(E), perron(E), Xnorm(Er), np.linalg.norm(Er, 2), Xnorm(E @ E)), flush=True)
    # schur/elimination variant (b): exact elimination of the coarse space = A := Z (J restricted)... see 57 sec 3
print("done %.0fs" % (time.time()-t0))
