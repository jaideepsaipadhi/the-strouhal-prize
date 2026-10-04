"""Newton-polish the FreeFEM seed directly in the FULL proof model (ring=1, wake=1); Newton-homotopy fallback.
Usage (in orbit65v5/):  PC_WORKERS=9 OMP_NUM_THREADS=7 python3 -u newton_ff.py orbit65v5_ffseed_D_N72_K8.npy [N=72] [K=8] | tee nff.log"""
import sys, os, time, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import spec_core, spec_pc, spec_newton as SN
t0 = time.time(); log = lambda *a: print("[%8.1fs]" % (time.time()-t0), *a, flush=True)
a = sys.argv[1:]; fs = a[0]; N = int(a[1]) if len(a) > 1 else 72; K = int(a[2]) if len(a) > 2 else 8; RE = 65.0
S = spec_core.Spec(N, N+1, K); S.set_conj(on=False)
S.RING_S = 1.0; S.WAKE_S = 1.0; S.set_wake(True); spec_pc.PcHarm.WAKE_DEFAULT = True
try:
    from threadpoolctl import threadpool_limits; threadpool_limits(max(1, int(os.environ.get('NEWTON_THREADS', '7'))))
except Exception: pass
_ls = SN.linsolve
def ls(*aa, **kw): kw['restart'] = 300; kw['maxiter'] = 3; return _ls(*aa, **kw)
SN.linsolve = ls
x = SN.S_proj(S, np.load(fs))
o = S.unpack(x)[1]; w1 = np.fft.fft(o, axis=0)[1]/S.NT; rv = (-np.arange(S.Np)) % S.Np
w1 = 0.5*(w1 + w1[:, rv]); ph = (w1/np.vdot(w1, w1).real).ravel()
R0 = S.resid(x, 'fixRe', 0.0, ph, RE); log("seed %s: |R|=%.3e  Om=%.6f St=%.5f drag=%.5f" % (fs, np.abs(R0).max(), x[-2], x[-2]/np.pi, x[-3]))
xn, nr, _ = SN.newton(S, x, 'fixRe', 'harm', None, phiref=ph, Ret=RE, tol=1e-10, maxit=8, fix=True, verbose=True)
if nr >= 1e-6:
    log("direct Newton stalled at |R|=%.2e -> Newton homotopy H = R(y) - (1-s) R(x0)" % nr)
    _r = S.resid; s_, ds, y = 0.0, 0.25, x
    try:
        while s_ < 1 - 1e-12:
            sn = min(1.0, s_ + ds); S.resid = lambda z, *aa, **kw: _r(z, *aa, **kw) - (1 - sn)*R0
            yn, h, _ = SN.newton(S, y, 'fixRe', 'harm', None, phiref=ph, Ret=RE, tol=1e-10 if sn >= 1 else 1e-8, maxit=6, fix=True, verbose=False)
            ok = h < (1e-9 if sn >= 1 else 1e-6); log("   s=%.4f ds=%.4f |H|=%.2e %s" % (sn, ds, h, "ok" if ok else "FAILED, halving"))
            if ok: y, s_, ds = yn, sn, min(0.5, 1.5*ds)
            else:
                ds /= 2
                if ds < 1e-3: raise SystemExit("homotopy collapsed at s=%.4f" % s_)
    finally: S.resid = _r
    xn = y; nr = np.abs(S.resid(xn, 'fixRe', 0.0, ph, RE)).max()
p, o, D, Om, Re = S.unpack(xn); fo = "orbit65v5_FF_N%d_K%d.npy" % (N, K); np.save(fo, xn)
log("FINAL |R|=%.2e  Om=%.8f St=%.6f drag=%.8f  (seed: Om %.6f, drag %.5f)  saved %s" % (nr, Om, Om/np.pi, D, x[-2], x[-3], fo))
log("PASS" if nr < 1e-10 else "NOT CONVERGED")
