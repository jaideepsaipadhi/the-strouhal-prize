"""Test candidate wall closures on a LINEAR forced problem about the orbit's time-mean flow.
A spurious wall mode shows up as a large, N-dependent near-wall response to smooth forcing placed away from the wall.
usage (cwd = dir with UNPATCHED spec_core, e.g. /workspace/fp/orig):
  python3 -u wallfix_test.py ORBIT.npy N0 K0 VARIANT N [kf=3]
VARIANT: W0 baseline (G0<-psi=0, F0<-psi_xi=0)
         W1 keep Poisson at wall; F0<-psi=0; F1<-psi_xi=0   (drop vorticity eq. at node 1)
         W2 keep Poisson at wall; F0<-psi=0; G1<-psi_xi=0   (drop Poisson at node 1)"""
import sys, os, time, numpy as np, scipy.linalg as sla
sys.path.insert(0, os.getcwd()); import spec_core
fs, N0, K0, V, N = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], int(sys.argv[5]); kf = int(sys.argv[6]) if len(sys.argv) > 6 else 3
K = kf; RE = 65.0; t0 = time.time()
S0 = spec_core.Spec(N0, N0+1, K0); x0 = np.load(fs); p0, o0, D, Om, Re = S0.unpack(x0)
Sm = spec_core.Spec(N0, N0+1, 0); xm = Sm.pack(p0.mean(0, keepdims=True), o0.mean(0, keepdims=True), D, Om, Re)  # time-mean state
S = spec_core.Spec(N, N+1, K); S.set_conj(on=False); S.RING_S = 1.0; S.WAKE_S = 1.0; S.set_wake(True)
x = spec_core.prolong(Sm, xm, S)                   # steady -> harmonics decouple; block k=kf is the linear operator L_kf
nf = S.nf
def rows(z):
    G, F = S.resid(z, 'steady', 0.0, None, RE, parts=True); R = S.resid(z, 'steady', 0.0, None, RE)
    Gr = R[:nf].reshape(S.NT, S.Nx, S.Np).copy(); Fr = R[nf:2*nf].reshape(S.NT, S.Nx, S.Np).copy()
    psi = S.unpack(z)[0]; psx0 = S.Dxh(psi)[:, 0, :]
    if V == "W1": Gr[:, 0, :] = G[:, 0, :]; Fr[:, 0, :] = psi[:, 0, :]; Fr[:, 1, :] = psx0
    if V == "W2": Gr[:, 0, :] = G[:, 0, :]; Fr[:, 0, :] = psi[:, 0, :]; Gr[:, 1, :] = psx0
    return np.concatenate([Gr.ravel(), Fr.ravel()])
# unknowns restricted to harmonic kf (real/imag via cos/sin in tau), rows projected likewise
tau = 2*np.pi*np.arange(S.NT)/S.NT; C, Sn = np.cos(kf*tau), np.sin(kf*tau)
m = S.Nx*S.Np; nb = 4*m                            # (psi_c, psi_s, om_c, om_s)
def lift(v):
    pc, ps, oc, os_ = v[:m], v[m:2*m], v[2*m:3*m], v[3*m:]
    P = C[:, None]*pc[None] + Sn[:, None]*ps[None]; O = C[:, None]*oc[None] + Sn[:, None]*os_[None]
    return S.pack(P.reshape(S.NT, S.Nx, S.Np), O.reshape(S.NT, S.Nx, S.Np), 0.0, 0.0, 0.0)
def proj(r):
    G = r[:nf].reshape(S.NT, -1); F = r[nf:].reshape(S.NT, -1); w = 2.0/S.NT
    return np.concatenate([w*C @ G, w*Sn @ G, w*C @ F, w*Sn @ F])
R0 = rows(x); h = 1e-7; A = np.empty((nb, nb))
for c in range(nb):
    e = np.zeros(nb); e[c] = 1.0; A[:, c] = proj(rows(x + h*lift(e)) - R0)/h
print("[%.0fs] %s N=%d k=%d: block assembled (n=%d)" % (time.time()-t0, V, N, kf, nb), flush=True)
# smooth forcing in the vorticity equation, localised at r ~ 3-6, angular mode sin(theta)
r = S.r[:, None]*np.ones((1, S.Np)); th = np.broadcast_to(S.theta, (S.Nx, S.Np)) if np.ndim(S.theta) == 2 else S.theta[None]*np.ones((S.Nx, 1))
g = np.exp(-((r - 4.5)/1.2)**2)*np.sin(th); g[0] = 0; g[-1] = 0
b = np.concatenate([np.zeros(2*m), g.ravel(), np.zeros(m)])
sol = sla.solve(A, b); oc = sol[2*m:3*m].reshape(S.Nx, S.Np); os_ = sol[3*m:].reshape(S.Nx, S.Np)
om = np.sqrt(oc**2 + os_**2)
sv = sla.svdvals(A/np.maximum(np.abs(A).max(1, keepdims=True), 1e-300))
print("  |om| response: wall(r<1.05) %.3e   1.05-3 %.3e   3-10 %.3e   (max %.3e)" % (om[S.r < 1.05].max(), om[(S.r >= 1.05) & (S.r < 3)].max(), om[(S.r >= 3) & (S.r < 10)].max(), om.max()))
print("  wall-row |om| at 6 phi samples:", " ".join("%.3e" % v for v in om[0, ::max(1, S.Np//6)]))
print("  row-scaled smallest singular values:", " ".join("%.2e" % v for v in sv[-5:]), " cond %.1e" % (sv[0]/sv[-1]))
print("[%.0fs] done" % (time.time()-t0))
