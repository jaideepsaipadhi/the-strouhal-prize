"""A5 border diagnostic (70_BORDER_CORE.md).  usage: python3 a5_border.py N K r1   (r1=0: raw old-orbit K2 content)
Sandbox, dense, float, INDICATIVE.  rdeal-patched scratch copy of spec_core (dealias + radial 3/2 rule)."""
import sys, os, time, numpy as np, scipy.linalg as sla, scipy.sparse as sp, scipy.sparse.linalg as spla
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lowk_lib as L, spec_core, spec_newton as SN
N = int(sys.argv[1]); K = int(sys.argv[2]); r1 = float(sys.argv[3]) if len(sys.argv) > 3 else 0.044
assert getattr(spec_core.Spec, 'RDEALIAS', False)
S0 = spec_core.Spec(24, 25, 2); S = spec_core.Spec(N, N+1, K)
for s in (S0, S): s.set_conj(on=False); s.RING_S = 1.0; s.WAKE_S = 1.0; s.set_wake(True)
x = spec_core.prolong(S0, np.load('/root/cyl/prod/orbit65_N24_Np25_K2.npy'), S)
p, o, Dg, Om, Re = S.unpack(x); kl = list(S.kt)
Hp, Ho = np.fft.fft(p, axis=0)/S.NT, np.fft.fft(o, axis=0)/S.NT; mx = lambda h: np.abs(h).max(); w0 = mx(Ho[0])
if r1 > 0:
    sh = {1: (Hp[1]/mx(Ho[1]), Ho[1]/mx(Ho[1])), 0: (Hp[2]/mx(Ho[2]), Ho[2]/mx(Ho[2]))}
    for k in range(1, K+1):
        amp = r1*w0*(1 if k == 1 else 0.45**(k-2)); fp, fo = sh[k % 2]; ph = np.exp(1j*0.7*k)
        for H, f in ((Hp, fp), (Ho, fo)): H[kl.index(k)] = amp*f*ph; H[kl.index(-k)] = np.conj(amp*f*ph)
    p = np.real(np.fft.ifft(Hp*S.NT, axis=0)); o = np.real(np.fft.ifft(Ho*S.NT, axis=0))
x = SN.S_proj(S, S.pack(p, o, Dg, Om, 65.0)); p, o = S.unpack(x)[:2]; Ho = np.fft.fft(o, axis=0)/S.NT
w1 = Ho[1]; rv = (-np.arange(S.Np)) % S.Np; w1 = 0.5*(w1 + w1[:, rv]); ph = (w1/np.vdot(w1, w1).real).ravel()
t0 = time.time(); D = L.build(S, x, ph); n = D['n']; A, U, V, C = D['A'], D['U'], D['V'], D['C']
print("N%d K%d r1=%g  n=%d  build %.0fs  |F|inf=%.2e  Om=%.4f" % (N, K, r1, n, time.time()-t0,
      np.abs(S.resid(x, 'fixRe', 0.0, ph, 65.0)).max(), S.unpack(x)[3]), flush=True)
print("C =\n", np.array2string(C, precision=4))
# time-translation vector t = d_tau x (field part), core layout
t = D['pre'](np.concatenate([S.dtau(p).ravel(), S.dtau(o).ravel()]))
u = U[:, 1]; phi = V[2]; nrm = np.linalg.norm
print("|A t|/(|A|_F/sqrt(n) |t|) = %.2e   (0 on an exact orbit)" % (nrm(A @ t)/(nrm(A)/np.sqrt(n)*nrm(t))))
print("phase row . t = %.4e  (|phi||t| = %.3e, cos = %.3f)" % (phi @ t, nrm(phi)*nrm(t), phi @ t/(nrm(phi)*nrm(t))))
print("Om column vs t: cos(u, A-range complement) below; |u| = %.3e" % nrm(u))
# emulate the exact orbit: A' = A - (A t) t^T/|t|^2  (A' t = 0, rank-one change of size |A t|/|t|)
Ap = A - np.outer(A @ t, t)/(t @ t)
def smin(M, k=4):
    s = sla.svdvals(M); return s[-k:][::-1], s[0]
def sv_full(M):
    Uu, s, Vt = sla.svd(M); return Uu, s, Vt
def bord(Am): return np.block([[Am, U], [V, C]])
def equil(M):
    r = 1/np.abs(M).max(1); M1 = M*r[:, None]; c = 1/np.abs(M1).max(0); return M1*c[None], r, c
res = {}
for name, Am in (((("state", A),) if not os.environ.get("LITE") else ()) + (("orbit-emul", Ap),)):
    sA, sAmax = smin(Am); Jb = bord(Am); sJ, sJmax = smin(Jb)
    Je, _, _ = equil(Jb); sJe, sJemax = smin(Je)
    Ae, _, _ = equil(Am); sAe, sAemax = smin(Ae)
    print("[%s] A    raw  sigma_min.. %s  max %.2e" % (name, " ".join("%.2e" % v for v in sA), sAmax))
    print("[%s] A    equil sigma_min.. %s  max %.2e" % (name, " ".join("%.2e" % v for v in sAe), sAemax))
    print("[%s] Jb   raw  sigma_min.. %s  max %.2e" % (name, " ".join("%.2e" % v for v in sJ), sJmax))
    print("[%s] Jb   equil sigma_min.. %s  max %.2e" % (name, " ".join("%.2e" % v for v in sJe), sJemax), flush=True)
    res[name] = (sA, sJ, sJe)
# singular vectors of A' (orbit-emulation): right null ~ t ?  left null vs u (Om column) ?
Uu, s, Vt = sv_full(Ap)
off, sz = D['off'], D['sz']; o1 = slice(off[1], off[1]+sz[1])
g = np.zeros(n); g[o1] = u[o1]
for gname, gg in (("u (full Om column)", u), ("u restricted to k=1", g)):
    Ag = Ap + np.outer(gg, phi); sg = phi @ np.linalg.solve(Ag, u)
    print("fill g = %-22s: sigma_min(A'+g phi^T) = %.3e ; sigma_g = phi^T Ahat_g^-1 u = %.6f ; ell.u/ell.g = %.6f" % (gname, sla.svdvals(Ag)[-1], sg, (Uu[:, -1] @ u)/(Uu[:, -1] @ gg)))
L1 = A[o1, o1]; L1h = L1 + np.outer(u[o1], phi[o1]); print("per-harmonic L1: sigma_min %.3e ; L1 + u1 phi1^T: %.3e" % (sla.svdvals(L1)[-1], sla.svdvals(L1h)[-1])); rn, ln = Vt[-1], Uu[:, -1]
print("A': right sing vec (min) cos with t = %.6f ; 2nd: %.3f" % (abs(rn @ t)/nrm(t), abs(Vt[-2] @ t)/nrm(t)))
print("A': left null . u / |u| = %.3e  (transversality of Om column; 0 => fold/degenerate)" % (abs(ln @ u)/nrm(u)))
print("A': sigma_1..3 from bottom %s" % " ".join("%.3e" % v for v in s[::-1][:3]))
# 3x3 Schur complements
BJ = L.BlockSolver(D, 0); SBJ = BJ.Sc
print("Schur with block-Jacobi P (what PcHarm/BlockSolver forms): svals", " ".join("%.3e" % v for v in sla.svdvals(SBJ)))
for name, Am in (("orbit-emul", Ap),):
    W = np.linalg.solve(Am, U); Sx = C - V @ W; sv = sla.svdvals(Sx)
    print("[%s] exact-core Schur C - V A^-1 U svals %s ; |A^-1 U| = %.2e" % (name, " ".join("%.3e" % v for v in sv), nrm(W, 2)))
# Rank-one kernel fill (70 §2): Ahat = A' + u phi^T/(phi.t)*(phi.t)  i.e. A' + u phi^T
Ah = Ap + np.outer(u, phi); sAh, sAhmax = smin(Ah)
th = np.linalg.solve(Ah, u)
print("Ahat = A' + u phi^T : sigma_min.. %s  max %.2e" % (" ".join("%.3e" % v for v in sAh), sAhmax))
print("   check Ahat^-1 u = t/(phi.t): rel err %.2e ;  phi^T Ahat^-1 u = %.12f (theory 1)" % (nrm(th - t/(phi @ t))/nrm(th), phi @ th))
# reduced border after the D/Re eliminations: which scalar rows are trivial?
print("V row norms (drag, Re, phase):", " ".join("%.3e" % nrm(v) for v in V), "; U col norms (D, Om, Re):", " ".join("%.3e" % nrm(U[:, c]) for c in range(3)))
# scaled border norms: bordered inverse norm in the unit-scaled border (u/|u|, phi/|phi|)
Jb = bord(Ap); luJ = sla.lu_factor(Jb); Ji = sla.lu_solve(luJ, np.eye(n+3))
print("‖Jb'^-1‖_2 = %.3e ; field-field %.3e ; field<-phase row %.3e ; Om<-field %.3e ; Om<-phase %.3e" % (
    nrm(Ji, 2), nrm(Ji[:n, :n], 2), nrm(Ji[:n, n+2]), nrm(Ji[n+1, :n]), abs(Ji[n+1, n+2])))
Ahi = np.linalg.inv(Ah)
print("‖Ahat^-1‖_2 = %.3e ; bound (1+|phi||t̂|)‖Ahat^-1‖ + |t̂| = %.3e (t̂ = t/phi.t, |t̂| = %.3e)" % (
    nrm(Ahi, 2), (1+nrm(phi)*nrm(t)/abs(phi @ t))*nrm(Ahi, 2) + nrm(t)/abs(phi @ t), nrm(t)/abs(phi @ t)))
# per-harmonic blocks: sigma_min equilibrated and raw (the A1 inputs), and ‖L_k^-1‖
off, sz = D['off'], D['sz']
for k in range(K+1):
    B = A[off[k]:off[k]+sz[k], off[k]:off[k]+sz[k]]; s = sla.svdvals(B); se = sla.svdvals(equil(B)[0])
    print("L_%d: n=%d ‖L^-1‖_2 = %.3e  sigma_max %.2e  equil sigma_min %.2e" % (k, sz[k], 1/s[-1], s[0], se[-1]))
