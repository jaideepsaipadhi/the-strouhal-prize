"""Spatial-resolution check: prolong an orbit N0 -> N1 (Np = N+1, same K), re-solve by Newton, compare.
usage (cwd must hold the spec_core you want; use the UNPATCHED one to match the N72 orbit):
  python3 -u resolve_check.py ORBIT_N0.npy N0 N1 K [gtol=1e-6] [ncalls=6] [target=1e-7]"""
import sys, os, time, numpy as np
sys.path.insert(0, os.getcwd())
import spec_core, spec_pc, spec_newton as SN
a = sys.argv[1:]; fs, N0, N1, K = a[0], int(a[1]), int(a[2]), int(a[3])
gt = float(a[4]) if len(a) > 4 else 1e-6; nc = int(a[5]) if len(a) > 5 else 6; tgt = float(a[6]) if len(a) > 6 else 1e-7
RE = 65.0; t0 = time.time(); log = lambda *s: print("[%7.1fs]" % (time.time()-t0), *s, flush=True)
def mk(N):
    S = spec_core.Spec(N, N+1, K); S.set_conj(on=False); S.RING_S = 1.0; S.WAKE_S = 1.0; S.set_wake(True); return S
spec_pc.PcHarm.WAKE_DEFAULT = True
S0, S1 = mk(N0), mk(N1)
_ls = SN.linsolve
def ls(*aa, **kw): kw['gtol'] = min(kw.get('gtol', gt), gt); kw['restart'] = 300; kw['maxiter'] = 6; return _ls(*aa, **kw)
SN.linsolve = ls
def phase(S, x):
    o = S.unpack(x)[1]; w1 = np.fft.fft(o, axis=0)[1]/S.NT; rv = (-np.arange(S.Np)) % S.Np
    w1 = 0.5*(w1 + w1[:, rv]); return (w1/np.vdot(w1, w1).real).ravel()
x0 = SN.S_proj(S0, np.load(fs)); ph0 = phase(S0, x0)
log("N0=%d: |R|=%.2e St=%.8f drag=%.8f" % (N0, np.abs(S0.resid(x0, 'fixRe', 0.0, ph0, RE)).max(), x0[-2]/np.pi, x0[-3]))
x = SN.S_proj(S1, spec_core.prolong(S0, x0, S1)); ph = phase(S1, x)
nr = np.abs(S1.resid(x, 'fixRe', 0.0, ph, RE)).max(); log("prolonged to N1=%d (n=%d): |R|=%.2e" % (N1, len(x), nr))
for c in range(nc):
    if nr < tgt: break
    xn, nrn, _ = SN.newton(S1, x, 'fixRe', 'harm', None, phiref=ph, Ret=RE, tol=tgt, maxit=2, fix=True, verbose=True)
    log("CALL %d: |R| %.2e -> %.2e  St=%.8f drag=%.8f" % (c, nr, nrn, xn[-2]/np.pi, xn[-3]))
    if nrn >= nr: log("no decrease; stopping"); break
    x, nr = xn, nrn; np.save("resolve_N%d_K%d.npy" % (N1, K), x)
np.save("resolve_N%d_K%d.npy" % (N1, K), x)
# ---- compare: restrict the N1 solution to the N0 grid and difference against the N0 orbit
xr = spec_core.prolong(S1, x, S0)
p0, o0, *_ = S0.unpack(x0); pr, orr, *_ = S0.unpack(xr)
O0 = np.fft.fft(o0, axis=0)/S0.NT; Or = np.fft.fft(orr, axis=0)/S0.NT
r = S0.r; bands = [("r<1.05", r < 1.05), ("1.05-3", (r >= 1.05) & (r < 3)), ("3-10", (r >= 3) & (r < 10)), ("10-30", (r >= 10) & (r < 30)), ("30-100", r >= 30)]
print("\nRESULT N%d -> N%d (final |R| at N%d = %.2e)" % (N0, N1, N1, nr))
print("  dSt = %.3e   (St %.8f -> %.8f)" % (x[-2]/np.pi - x0[-2]/np.pi, x0[-2]/np.pi, x[-2]/np.pi))
print("  dCd = %.3e   (drag %.8f -> %.8f)" % (x[-3] - x0[-3], x0[-3], x[-3]))
print("  per k: max|om_k(N%d) - om_k(N%d restricted)| / max|om_k(N%d)|, by radial band" % (N0, N1, N0))
print("   k  " + " ".join("%9s" % b for b, _ in bands) + "   all")
for k in range(K+1):
    d = np.abs(O0[k] - Or[k]); s = np.abs(O0[k]).max() + 1e-300
    print("  %2d  " % k + " ".join("%9.1e" % (d[m].max()/s) for _, m in bands) + "  %9.1e" % (d.max()/s))
# tails of the N1 solution (same measures as where_tail.py)
p1, o1, *_ = S1.unpack(x); O1 = np.fft.fft(o1, axis=0)/S1.NT; M = (S1.Np-1)//2
print("  tails at N%d (angular last-8 / max, radial last-8 / max):" % N1)
for k in range(K+1):
    F = np.abs(np.fft.fft(O1[k], axis=1)); at = max(F[:, M-7:M+1].max(), F[:, -M:-M+8].max())/(F.max()+1e-300)
    c = np.abs(np.fft.fft(np.concatenate([O1[k], O1[k][-2:0:-1]], axis=0), axis=0)[:N1+1]); rt = c[-8:].max()/(c.max()+1e-300)
    print("   k=%d  ang %.1e  rad %.1e" % (k, at, rt))
log("done")
