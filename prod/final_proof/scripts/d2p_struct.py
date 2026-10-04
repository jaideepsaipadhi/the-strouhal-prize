"""48_D2_EP section 3c: is there a STRUCTURAL (certinv-level, no all-column work) bound for the bulk of E = G(I-Pi)G ?
G = -P^-1 J_off (P = bordered block-Jacobi, J_off = harmonic coupling).  Split each P_k^-1 = Q_k + (top r_k singular part);
G_s = -Q J_off.  Report: block-majorant rho of G_s (what certinv + explicit J_kq norms can certify), ||G_s||_2, ||I-Pi||_2,
and rank of the removed part.  usage: SPEC_CORE_DIR=<patched> R1=0.044 python3 d2p_struct.py N K m"""
import sys, os, numpy as np, scipy.linalg as sla, scipy.sparse.linalg as spla
HERE = os.path.dirname(os.path.abspath(__file__)); CORE = os.environ['SPEC_CORE_DIR']
sys.path.insert(0, HERE); sys.path.insert(0, CORE)
import spec_core, spec_newton as SN; assert spec_core.Spec.RDEALIAS
import lowk_lib as L
N, K, m = map(int, sys.argv[1:4])
S0 = spec_core.Spec(24, 25, 2); S = spec_core.Spec(N, N+1, K)
for s in (S0, S): s.set_conj(on=False); s.RING_S = 1.0; s.WAKE_S = 1.0; s.set_wake(True)
x = spec_core.prolong(S0, np.load(os.environ.get('ORB', '/root/cyl/prod/orbit65_N24_Np25_K2.npy')), S)
R1 = float(os.environ.get('R1', 0))
if R1 > 0:   # identical synthetic state to d2p_measure
    p_, o_, Dg, Om, Re = S.unpack(x); Hp, Ho = np.fft.fft(p_, axis=0)/S.NT, np.fft.fft(o_, axis=0)/S.NT; kl = list(S.kt)
    mx = lambda h: np.abs(h).max(); w0 = mx(Ho[0]); sh = {1: (Hp[1]/mx(Ho[1]), Ho[1]/mx(Ho[1])), 0: (Hp[2]/mx(Ho[2]), Ho[2]/mx(Ho[2]))}
    for k in range(1, K+1):
        amp = R1*w0*(1 if k == 1 else 0.45**(k-2)); fp, fo = sh[k % 2]; e = np.exp(1j*0.7*k)
        for H, f in ((Hp, fp), (Ho, fo)): H[kl.index(k)] = amp*f*e; H[kl.index(-k)] = np.conj(amp*f*e)
    x = S.pack(np.real(np.fft.ifft(Hp*S.NT, axis=0)), np.real(np.fft.ifft(Ho*S.NT, axis=0)), Dg, Om, 65.0)
x = SN.S_proj(S, x); o = S.unpack(x)[1]; Ho = np.fft.fft(o, axis=0)/S.NT; w1 = Ho[1]; rv = (-np.arange(S.Np)) % S.Np
w1 = 0.5*(w1 + w1[:, rv]); ph = (w1/np.vdot(w1, w1).real).ravel()
D = L.build(S, x, ph); Jb = L.bordered(D); n = D['n']; Nn = n+3; off, sz = D['off'], D['sz']
blk = [np.r_[np.arange(off[k], off[k]+sz[k]), np.arange(n, Nn) if k == 0 else []].astype(int) for k in range(K+1)]
Pb = Jb.copy()          # = BlockSolver(D,0): block-diagonal core A_kk, FULL border U, V, C (phase row lives on k=1)
for k in range(K+1):
    for q in range(K+1):
        if k != q: Pb[off[k]:off[k]+sz[k], off[q]:off[q]+sz[q]] = 0
Joff = Jb - Pb; Pinv = np.linalg.inv(Pb); G = -Pinv @ Joff
n2 = lambda A: np.linalg.norm(A, 2)
bn = lambda X: np.array([[n2(X[np.ix_(a, b)]) for b in blk] for a in blk])
# coarse projector as in lowk_lib.deflation_E
BJ = L.BlockSolver(D, 0); Eb = spla.LinearOperator((Nn, Nn), matvec=lambda v: v - BJ.solve(Jb @ v), dtype=float)
w, V = spla.eigs(Eb, k=m, which='LM', tol=1e-6, maxiter=5000); Zr = np.concatenate([V.real, V.imag], 1)
Zb, sv, _ = np.linalg.svd(Zr, full_matrices=False); Zb = Zb[:, sv > 1e-8*sv[0]]
Pi = Zb @ np.linalg.solve(Zb.T @ Jb @ Zb, Zb.T @ Jb); IPi = np.eye(Nn) - Pi
E = G @ IPi @ G
print("N%d K%d m=%d Nn=%d  ||G||=%.2e rho(G)=%.3f  ||I-Pi||=%.2e  ||E||=%.2e rho(E)=%.4f" % (N, K, m, Nn, n2(G),
      np.abs(np.linalg.eigvals(G)).max(), n2(IPi), n2(E), np.abs(np.linalg.eigvals(E)).max()))
print("  per-block ||P^-1 diag blocks||: %s   ||J_off||=%.2e" % (" ".join("%.2e" % n2(Pinv[np.ix_(b, b)]) for b in blk), n2(Joff)))
for rk in (0, 2, 4, 8, 16):
    Q = Pinv.copy(); tot = 0
    for b in blk:
        if rk == 0: continue
        U, s, Vt = np.linalg.svd(Pinv[np.ix_(b, b)]); Q[np.ix_(b, b)] -= (U[:, :rk]*s[:rk]) @ Vt[:rk]; tot += rk
    Gs = -Q @ Joff; M = bn(Gs); Es = Gs @ IPi @ Gs; Me = bn(Es)
    print("  r_k=%-2d (rank removed %3d): max||Q_k||=%.2e  ||G_s||=%.2e rho(M(G_s))=%.2e | E_s=G_s(I-Pi)G_s: ||E_s||=%.2e rho(M(E_s))=%.2e" % (
          rk, tot, max(n2(Q[np.ix_(b, b)]) for b in blk), n2(Gs), np.abs(np.linalg.eigvals(M)).max(), n2(Es), np.abs(np.linalg.eigvals(Me)).max()), flush=True)

# ---- coarse-projector conditioning and the least-squares (J^T J-orthogonal) coarse correction --------------------------
Ac = Zb.T @ Jb @ Zb; print("\n  Galerkin coarse: cond(Z^T J Z)=%.2e  ||Pi||=%.2e  (Z orthonormal, %d cols)" % (np.linalg.cond(Ac), n2(Pi), Zb.shape[1]))
JZ = Jb @ Zb; PiL = Zb @ np.linalg.lstsq(JZ, Jb, rcond=None)[0]            # J(I-PiL) = (I - QQ^T) J, Q = orth(JZ)
Ji = np.linalg.inv(Jb); ev = lambda A: np.abs(np.linalg.eigvals(A)).max()
for nm, Pj in (('Galerkin', Pi), ('LSQ', PiL)):
    Ex = G @ (np.eye(Nn) - Pj) @ G; Er = Jb @ Ex @ Ji; P1 = np.eye(Nn); P2 = np.eye(Nn); a, b = [], []
    for p in range(8): P1 = Ex @ P1; P2 = Er @ P2; a.append(n2(P1)); b.append(n2(P2))
    print("  [%-8s] ||I-Pi||=%.2e rho(E)=%.4f\n     ||E^p||_2        p=1..8: %s\n     ||J E^p J^-1||_2 p=1..8: %s" % (nm, n2(np.eye(Nn)-Pj), ev(Ex),
          " ".join("%.2e" % v for v in a), " ".join("%.2e" % v for v in b)), flush=True)
print("  residual-frame smoother ||I - J P^-1||=%.2e  (the J-frame LSQ bound is <= this^2)" % n2(np.eye(Nn) - Jb @ Pinv))
