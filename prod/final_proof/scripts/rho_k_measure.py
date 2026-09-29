"""rho_k_measure.py -- inter-harmonic contraction of the NK linearisation (36_LOWK_COUPLING.md), matrix-free, memory-light.

Measures, for the bordered Jacobian J = DF(x) of spec_core.resid ('fixRe', Fix(S)):
  (1) rho_BJ     = rho(I - P_BJ^-1 J), P_BJ = EXACT per-harmonic diagonal blocks B_k (harm2's diagonal: dealiased,
                   resid's wake_Cm closure), bordered (3x3 Schur) -- the per-harmonic block-Jacobi iteration;
                   plus the top |eigenvalues| and how many exceed 1, 1/2, 1/4 (= coarse-space size needed);
  (2) rho_k0     = rho of the same iteration restricted to harmonics |k| >= k0 (principal subsystem; crossover k*);
  (3) rho_DEF(m) = rho of the DEFLATED two-level iteration  E = G (I - Z (Z^T J Z)^-1 Z^T J) G,  G = I - P_BJ^-1 J,
                   Z = orthonormal real basis of the m dominant eigenvectors of G (ARPACK); sqrt(rho) = per-smoothing rate.
J v: exact field part by one large central difference (resid is quadratic in the fields), scalar columns by FD
(as spec_newton.linsolve).  Memory: the K+1 dense parity blocks (N72/Np73: ~0.5 GB each) + ARPACK basis (ncv vectors).

Usage (run dir holds the DEALIAS-PATCHED spec_core.py, spec_pc.py, spec_newton.py, omann.py and this dir's spec_pc2.py):
  python3 -u rho_k_measure.py ORBIT.npy N K [--m 16,32,64] [--k0 1,2,3,4,6] [--nev 12] [--tol 1e-3] [--phiref PH.npy]
  e.g.  cd /workspace/fp && python3 -u rho_k_measure.py /workspace/orbit65v5/orbit65v5_FF2_N72_K8_POL.npy 72 8 \
            --m 16,32,64 --k0 1,2,3,4,6 | tee rho_k_N72.log
"""
import sys, os, time, argparse, numpy as np, scipy.linalg as sla, scipy.sparse.linalg as spla
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.getcwd()); sys.path.insert(1, here)
if os.environ.get('SPEC_CORE_DIR'): sys.path.insert(0, os.environ['SPEC_CORE_DIR'])
import spec_core, spec_pc, spec_newton as SN, spec_pc2

ap = argparse.ArgumentParser(); ap.add_argument('orbit'); ap.add_argument('N', type=int); ap.add_argument('K', type=int)
ap.add_argument('--Np', type=int, default=None); ap.add_argument('--m', default='16,32,64'); ap.add_argument('--k0', default='1,2,3,4,6')
ap.add_argument('--nev', type=int, default=12); ap.add_argument('--tol', type=float, default=1e-3); ap.add_argument('--phiref', default=None)
ap.add_argument('--Re', type=float, default=65.0)
a = ap.parse_args(); t0 = time.time()
log = lambda *s: print("[%7.1fs]" % (time.time()-t0), *s, flush=True)
src = open(spec_core.__file__).read()
log("spec_core = %s  %s" % (spec_core.__file__, "DEALIAS-PATCHED" if "DEALIASED" in src else "*** UNPATCHED: blocks will not match resid ***"))
S = spec_core.Spec(a.N, a.Np or a.N+1, a.K); S.set_conj(on=False); S.RING_S = 1.0; S.WAKE_S = 1.0; S.set_wake(True)
spec_pc.PcHarm.WAKE_DEFAULT = True
x = SN.S_proj(S, np.load(a.orbit)); assert len(x) == 2*S.nf+3
if a.phiref: ph = np.load(a.phiref)
else:
    o = S.unpack(x)[1]; w1 = np.fft.fft(o, axis=0)[1]/S.NT; rv = (-np.arange(S.Np)) % S.Np; w1 = 0.5*(w1 + w1[:, rv])
    ph = (w1/np.vdot(w1, w1).real).ravel()
o = S.unpack(x)[1]; H = np.abs(np.fft.fft(o, axis=0)/S.NT).max((1, 2))
log("orbit %s  N=%d Np=%d K=%d  max|om_k|/max|om_0|: %s" % (a.orbit, S.N, S.Np, S.K, " ".join("%.3g" % (h/H[0]) for h in H[:S.K+1])))
R = S.resid(x, 'fixRe', 0.0, ph, a.Re); log("|F(x)|_inf = %.2e" % np.abs(R).max())


class BJExact(spec_pc2.PcCoupled):
    """per-harmonic block Jacobi with harm2's EXACT diagonal blocks (no inter-harmonic core)."""
    def _build_core(self, S, x, dtype):
        Nx, Np, Kc = S.Nx, S.Np, self.Kc; Om = x[-2]; WS = float(getattr(S, 'WAKE_S', 1.0)); wake = getattr(S, 'WAKE', False) and S.K > 0
        Q1 = {sg: self._Q1(sg) for sg in (1, -1)}; par = lambda k: -(-1)**(abs(k) % 2)
        Pn = {sg: Q1[sg][:Np, :].toarray()[:, :Q1[sg].shape[1]//Nx] for sg in (1, -1)}
        self.bj = {}
        if wake:   # j = 0 part of resid's exact wake ring flux (harm2 adds it with the off-diagonal loop)
            psi, om = S.unpack(x)[:2]; NT = S.NT; nu = 2.0/x[-1]; Npp = S.Npp; ip = S.kp % Npp
            pad = lambda Y: np.fft.ifft((lambda H_: (lambda P_: (P_.__setitem__((slice(None), ip), H_), P_)[1])(np.zeros((Y.shape[0], Npp) + Y.shape[2:], complex)))(np.fft.fft(Y, axis=1)), axis=1)*(Npp/Np)
            trunc = lambda Y: np.fft.ifft(np.fft.fft(Y, axis=1)[:, ip], axis=1)*(Np/Npp)
            A0 = (psi[:, -1, :] @ S.DthL.T).mean(0); B0 = om[:, -1, :].mean(0); wq = S._wq
            fl = lambda c, Yp: wq @ trunc((pad(c[None])[0][:, None]*Yp)[None])[0]
            import scipy.sparse as sp_
            Ip = sp_.identity(Np, format='csr'); Dp = sp_.csr_matrix(S.Dphi)
            XiE = sp_.kron(sp_.csr_matrix(S.Dx), Ip, format='csr'); Ph = sp_.kron(sp_.identity(Nx, format='csr'), Dp, format='csr')
            Dxt = (XiE + sp_.diags(np.broadcast_to(S.c, (Nx, Np)).ravel()) @ Ph).tocsr()
        for k in range(Kc+1):
            B = self.raw[k][0].astype(complex); mk = B.shape[0]//2; P = Pn[par(k)]; wN = np.arange(mk - P.shape[1], mk)
            if wake and k >= 1:
                if self.wake_closure: B[np.ix_(wN, mk+wN)] += P.T @ (spec_pc.PcHarm._wake_C(self, k, Om)*WS) @ P
                B[np.ix_(wN, mk+wN)] -= WS*(P.T @ S.wake_Cm(k, Om) @ P)
                sg = par(k); PnP = pad(P[None])[0]; DPnP = pad((S.DthL @ P)[None])[0]
                DxN = np.asarray((Dxt[(Nx-1)*Np:] @ Q1[sg]).todense())
                rom = np.zeros(mk, complex); rps = np.zeros(mk, complex)
                rom[wN] = fl(A0, PnP); rps[wN] = fl(B0, DPnP); rom = rom - nu*(wq @ DxN)
                cf = -WS/(2*np.pi*1j*k*Om)*(P.T @ np.ones(Np))
                B[wN, :mk] += cf[:, None]*rps[None, :]; B[wN, mk:] += cf[:, None]*rom[None, :]
            if k == 0: B = B.real
            r = 1/np.abs(B).max(1); B *= r[:, None]; c = 1/np.abs(B).max(0); B *= c[None]
            self.bj[k] = (sla.lu_factor(B, overwrite_a=True, check_finite=False), r, c)
            self.raw[k] = None
        self.raw = {}; self.ncore = 0; self._core = 'bj'; self.t_lu = 0.0
    def _binv(self, rf):
        if not hasattr(self, 'bj'): return np.zeros_like(rf)
        S = self.S; nf = self.nf; NT, mm = S.NT, S.Nx*S.Np; kl = list(S.kt)
        rG = np.fft.fft(rf[:nf].reshape(NT, mm), axis=0); rF = np.fft.fft(rf[nf:].reshape(NT, mm), axis=0)
        zG = np.zeros_like(rG); zF = np.zeros_like(rF)
        for k in range(S.K+1):
            q = kl.index(k); Q = self._Q(k); b = Q.T @ np.concatenate([rG[q], rF[q]]); lu, r, c = self.bj[k]
            if k == 0: b = b.real
            z = Q @ (c*sla.lu_solve(lu, r*b, check_finite=False))
            zG[q], zF[q] = z[:mm], z[mm:]
            if k: qn = kl.index(-k); zG[qn], zF[qn] = np.conj(z[:mm]), np.conj(z[mm:])
        return np.concatenate([np.real(np.fft.ifft(zG, axis=0)).ravel(), np.real(np.fft.ifft(zF, axis=0)).ravel()])


pc = BJExact(S, None, x, 'fixRe', 0.0, ph, 50.0, verbose=False)
log("P_BJ built (exact diagonal blocks k=0..%d)" % S.K)
n = len(x); nf2 = n - 3; xs = max(1.0, np.abs(x).max()); U = np.zeros((n, 3))
for c_ in range(3):
    h = 1e-4*max(1.0, abs(x[nf2+c_])); e = np.zeros(n); e[nf2+c_] = h
    U[:, c_] = (S.resid(x+e, 'fixRe', 0.0, ph, a.Re) - S.resid(x-e, 'fixRe', 0.0, ph, a.Re))/(2*h)
cnt = [0]
def Jv(v):
    cnt[0] += 1; vf = v.copy(); vf[nf2:] = 0; nv = np.abs(vf).max(); out = U @ v[nf2:]
    if nv > 0:
        t = 0.1*xs/nv; out = out + (S.resid(x+t*vf, 'fixRe', 0.0, ph, a.Re) - S.resid(x-t*vf, 'fixRe', 0.0, ph, a.Re))/(2*t)
    return out
Pinv = lambda r: SN.S_proj(S, pc.solve(r))
G = lambda v: (lambda w: w - Pinv(Jv(w)))(SN.S_proj(S, v))
def eigs(f, nev, tol=a.tol, vecs=False):
    op = spla.LinearOperator((n, n), matvec=f, dtype=float)
    v0 = SN.S_proj(S, np.random.default_rng(1).standard_normal(n))
    return spla.eigs(op, k=nev, which='LM', tol=tol, v0=v0, ncv=min(n-1, max(2*nev+1, 20)), maxiter=10000, return_eigenvectors=vecs)

# (1) block Jacobi
ms = [int(v) for v in a.m.split(',') if v]; nev = max([a.nev] + ms)
c0 = cnt[0]; w, V = eigs(G, nev, vecs=True); o_ = np.argsort(-np.abs(w)); w, V = w[o_], V[:, o_]
log("BJ: rho(I - P_BJ^-1 J) = %.4f   (%d J-matvecs)" % (abs(w[0]), cnt[0]-c0))
log("    top |eig|: %s" % " ".join("%.3f" % v for v in np.abs(w)))
for th in (1.0, 0.5, 0.25): log("    #|eig| > %.2f : %d%s" % (th, (np.abs(w) > th).sum(), "  (>= nev: raise --m)" if (np.abs(w) > th).sum() >= len(w) else ""))

# (2) principal subsystem |k| >= k0
def mask(v, k0):
    f = v[:nf2].reshape(2, S.NT, -1); Fh = np.fft.fft(f, axis=1); Fh[:, np.abs(S.kt) < k0] = 0
    out = np.zeros_like(v); out[:nf2] = np.real(np.fft.ifft(Fh, axis=1)).ravel(); return out
for k0 in [int(v) for v in a.k0.split(',') if v]:
    if k0 > S.K: continue
    c0 = cnt[0]; ev = eigs(lambda v: mask(G(mask(v, k0)), k0), 3)
    log("rho_BJ restricted to |k| >= %d : %.4f   (%d matvecs)" % (k0, np.abs(ev).max(), cnt[0]-c0))

# (3) deflated two-level
for m in ms:
    Zr = np.concatenate([V[:, :m].real, V[:, :m].imag], 1); Zr = np.stack([SN.S_proj(S, z) for z in Zr.T], 1)
    Z, sv, _ = np.linalg.svd(Zr, full_matrices=False); Z = Z[:, sv > 1e-8*sv[0]]
    JZ = np.stack([Jv(z) for z in Z.T], 1); luc = sla.lu_factor(Z.T @ JZ)
    cc = lambda e: e - Z @ sla.lu_solve(luc, Z.T @ Jv(e))
    c0 = cnt[0]; ev = eigs(lambda v: G(cc(G(v))), 4)
    r_ = np.abs(ev).max()
    log("DEFLATED m=%d (dim Z=%d): rho(E) = %.4f  per-smoothing %.4f   (%d matvecs)" % (m, Z.shape[1], r_, r_**.5, cnt[0]-c0))
log("done, %d J-matvecs total" % cnt[0])
