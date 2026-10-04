"""Newton on the FF seed with a TIGHT linear solve (gtol) and a FRESH preconditioner every step; saves every iterate.
Usage (in orbit65v5/): python3 -u newton_ff2.py SEED.npy [N=72] [K=8] [gtol=1e-6] [maxit=10]"""
import sys, os, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import spec_core, spec_pc, spec_newton as SN
a = sys.argv[1:]; fs = a[0]; N = int(a[1]) if len(a) > 1 else 72; K = int(a[2]) if len(a) > 2 else 8
gt = float(a[3]) if len(a) > 3 else 1e-6; maxit = int(a[4]) if len(a) > 4 else 10; RE = 65.0; t0 = time.time()
log = lambda *s: print("[%7.1fs]" % (time.time()-t0), *s, flush=True)
S = spec_core.Spec(N, N+1, K); S.set_conj(on=False)
S.RING_S = 1.0; S.WAKE_S = 1.0; S.set_wake(True); spec_pc.PcHarm.WAKE_DEFAULT = True
_ls = SN.linsolve
def ls(*aa, **kw): kw['gtol'] = min(kw.get('gtol', gt), gt); kw['restart'] = 300; kw['maxiter'] = 6; return _ls(*aa, **kw)
SN.linsolve = ls
x = SN.S_proj(S, np.load(fs))
o = S.unpack(x)[1]; w1 = np.fft.fft(o, axis=0)[1]/S.NT; rv = (-np.arange(S.Np)) % S.Np
w1 = 0.5*(w1 + w1[:, rv]); ph = (w1/np.vdot(w1, w1).real).ravel()
nr = np.abs(S.resid(x, 'fixRe', 0.0, ph, RE)).max(); log("seed |R|=%.3e St=%.6f drag=%.6f" % (nr, x[-2]/np.pi, x[-3]))
for it in range(maxit):
    xn, nrn, st = SN.newton(S, x, 'fixRe', 'harm', None, phiref=ph, Ret=RE, tol=1e-11, maxit=2, fix=True, verbose=True)
    log("ITER %d: |R| %.3e -> %.3e  St=%.8f drag=%.8f" % (it, nr, nrn, xn[-2]/np.pi, xn[-3]))
    np.save("orbit65v5_FF2_N%d_K%d_it%d.npy" % (N, K, it), xn)
    if nrn >= nr: log("no decrease; stopping"); break
    x, nr = xn, nrn
    if nr < 1e-10: break
np.save("orbit65v5_FF2_N%d_K%d.npy" % (N, K), x); log("FINAL |R|=%.2e St=%.8f drag=%.8f %s" % (nr, x[-2]/np.pi, x[-3], "PASS" if nr < 1e-10 else "NOT CONVERGED"))
