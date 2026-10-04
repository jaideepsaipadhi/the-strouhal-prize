"""Localise the spurious near-wall k>=2 content.  cwd must hold the spec_core that produced the orbits (unpatched 'orig').
usage: python3 -u wall_diag.py ORBIT_A.npy NA ORBIT_B.npy NB K
  (A) dropped wall equations: at the wall the code REPLACES G by psi=0 and F by psi_xi=0; here we evaluate the
      dropped G (= Lap psi + om, r^2-scaled) and dropped F (vorticity eq.) at the wall, per harmonic, for orbit A.
  (B) radial Chebyshev spectrum of om_k at the worst phi, orbit A (is the anomaly a top-mode / tau component?).
  (C) NEAR-NULL TEST: d = restrict(B -> grid A) - A.  If d is a spurious discrete mode, the Jacobian of A's system
      barely sees it:  |J_A d| / (|J_A| |d|) << 1.  Reported for all of d and for d restricted to k>=2 near the wall."""
import sys, os, numpy as np
sys.path.insert(0, os.getcwd()); import spec_core, spec_newton as SN
fa, NA, fb, NB, K = sys.argv[1], int(sys.argv[2]), sys.argv[3], int(sys.argv[4]), int(sys.argv[5]); RE = 65.0
def mk(N):
    S = spec_core.Spec(N, N+1, K); S.set_conj(on=False); S.RING_S = 1.0; S.WAKE_S = 1.0; S.set_wake(True); return S
SA, SB = mk(NA), mk(NB); xa = SN.S_proj(SA, np.load(fa)); xb = np.load(fb)
def phase(S, x):
    o = S.unpack(x)[1]; w1 = np.fft.fft(o, axis=0)[1]/S.NT; rv = (-np.arange(S.Np)) % S.Np
    w1 = 0.5*(w1 + w1[:, rv]); return (w1/np.vdot(w1, w1).real).ravel()
ph = phase(SA, xa); R = lambda x: SA.resid(x, 'fixRe', 0.0, ph, RE)
H = lambda f: np.fft.fft(f, axis=0)/SA.NT
psi, om, D, Om, Re = SA.unpack(xa)
G, F = SA.resid(xa, 'fixRe', 0.0, ph, RE, parts=True)
Gh, Fh, Oh = H(G), H(F), H(om)
print("(A) dropped wall equations, orbit A (N=%d): max over phi at the wall row" % NA)
print("   k   |om_k wall|   |G_dropped|   |F_dropped|   |G|/|om|")
for k in range(K+1):
    ow = np.abs(Oh[k, 0]).max(); g = np.abs(Gh[k, 0]).max(); f = np.abs(Fh[k, 0]).max()
    print("  %2d   %10.3e   %10.3e   %10.3e   %8.1e" % (k, ow, g, f, g/(ow+1e-300)))
print("(B) radial Chebyshev |coeffs| of om_k at the phi of max wall |om_k| (orbit A), every 8th coefficient:")
for k in (1, 2, 3, 4):
    j = int(np.argmax(np.abs(Oh[k, 0]))); f = Oh[k][:, j]
    c = np.abs(np.fft.fft(np.concatenate([f, f[-2:0:-1]]))[:NA+1])/NA
    print("   k=%d phi-idx %2d: " % (k, j) + " ".join("%.1e" % v for v in c[::8]) + "  | last %.1e" % c[-1])
xbr = SN.S_proj(SA, spec_core.prolong(SB, xb, SA)); d = xbr - xa
R0 = R(xa); nd = np.linalg.norm(d)
def Jv(v, h=1e-6):
    t = h*max(1.0, np.linalg.norm(xa))/max(np.linalg.norm(v), 1e-300); return (R(xa + t*v) - R(xa - t*v))/(2*t)
v = np.random.default_rng(0).standard_normal(len(xa)); v[-3:] = 0; v = SN.S_proj(SA, v)
Jnorm = np.linalg.norm(Jv(v))/np.linalg.norm(v)
print("(C) near-null test (|R_A(x_A)| = %.1e; typical |J v|/|v| on random v = %.3e)" % (np.abs(R0).max(), Jnorm))
for lab, mask in (("all of d", None), ("d, k>=2 only, r<1.3", "wall"), ("d, k>=2 only, r>=3", "far"), ("d, k<=1 only", "low")):
    dd = d.copy()
    if mask is not None:
        p, o, *_ = SA.unpack(dd); P = np.fft.fft(p, axis=0); O = np.fft.fft(o, axis=0); kk = np.abs(SA.kt)
        keep = np.zeros((SA.NT, SA.Nx, 1), bool)
        if mask == "wall": keep[:, :, 0] = (kk[:, None] >= 2) & (SA.r[None, :] < 1.3)
        if mask == "far":  keep[:, :, 0] = (kk[:, None] >= 2) & (SA.r[None, :] >= 3)
        if mask == "low":  keep[:, :, 0] = (kk[:, None] <= 1)
        P = np.where(keep, P, 0); O = np.where(keep, O, 0)
        dd = SA.pack(np.real(np.fft.ifft(P, axis=0)), np.real(np.fft.ifft(O, axis=0)), 0.0, 0.0, 0.0)
        dd[-3:] = 0
    n = np.linalg.norm(dd)
    if n == 0: print("   %-24s empty" % lab); continue
    r = np.linalg.norm(Jv(dd))/n
    print("   %-24s |d|=%.3e  |J d|/|d| = %.3e  (ratio to typical %.1e)" % (lab, n, r, r/Jnorm))
