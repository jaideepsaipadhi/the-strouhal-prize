"""orbit65v5.py -- Re=65 periodic orbit: time-step to the attractor on a wake-resolving grid, then Newton-polish.

Why this version: every earlier grid (N <= 48) was below the wake-resolution minimum (spec_core.Spec.n_required:
N >= 65 for harmonic k=1 at Om ~ 0.40), which is what starved the time-stepper and stalled Newton. N=72 resolves k=1.
Stability check done at N=72 (40 time units, dt=0.01): stable, clean shedding at period ~15.6.

Usage:  PC_WORKERS=9 OMP_NUM_THREADS=64 python3 -u orbit65v5.py [N=72] [K=8] [dt=0.01] [tmax=600] [ptol=5e-3] | tee v5.log
Output: orbit65v5_N{N}_K{K}.npy (Newton-converged orbit), orbit65v5_seed_N{N}_K{K}.npy (time-stepped seed).
Printed checks: shedding period/St and drag vs published values; |R|_inf per Newton iteration; PASS if |R| < 1e-10."""
import sys, os, time, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import spec_core, spec_pc, spec_newton as SN, tstep65
t0 = time.time()
def log(*a): print("[%8.1fs]" % (time.time()-t0), *a, flush=True)
a = sys.argv[1:]
N = int(a[0]) if len(a) > 0 else 72
K = int(a[1]) if len(a) > 1 else 8
DT = float(a[2]) if len(a) > 2 else 0.01
TMAX = float(a[3]) if len(a) > 3 else 600.0
PTOL = float(a[4]) if len(a) > 4 else 5e-3        # stop stepping once 3 successive periods agree to this
RE = 65.0
need = spec_core.Spec.n_required(0.40, k=1)
log("N=%d K=%d dt=%g tmax=%g ; wake-resolution minimum for k=1: N >= %d%s" % (N, K, DT, TMAX, need, "" if N >= need else "  *** BELOW MINIMUM ***"))

S = spec_core.Spec(N, N+1, K); S.set_conj(on=False)
fs = os.path.join(HERE, "orbit65v5_seed_N%d_K%d.npy" % (N, K))
if os.path.exists(fs):
    xs = np.load(fs); log("seed: reusing", fs)
else:
    X = np.load(os.path.join(HERE, "orbit_Re50_64x48_R100_K3.npy"))
    x0 = SN.S_proj(S, SN.Transfer(S, 64, 48).from_fd(X, 3)); p, o, D0, Om0, _ = S.unpack(x0)
    xs, info = tstep65.seed(S, p[0], o[0], D0, RE, dt=DT, tmax=TMAX, per_tol=PTOL, log=log,
                            ckpt=os.path.join(HERE, "orbit65v5_ckpt_N%d.npz" % N))
    np.save(fs, xs)
Om, D = S.unpack(xs)[3], S.unpack(xs)[2]
st_pub = -3.3265/RE + 0.1816 + 1.6e-4*RE          # Williamson (1988) fit, laminar parallel shedding
log("seed: Om=%.5f  St=%.4f (published ~%.3f)  mean drag=%.4f" % (Om, Om/np.pi, st_pub, D))

# Newton: 9 parallel block builds x 7 BLAS threads (stepping above used every thread)
try:
    from threadpoolctl import threadpool_limits; threadpool_limits(max(1, int(os.environ.get('NEWTON_THREADS', '7'))))
except Exception as e: log("threadpoolctl unavailable (%s); Newton uses OMP_NUM_THREADS per worker" % e)
# STAGED NEWTON (homotopy). The stepper solved the problem with the STEADY ring symbol for every harmonic and no wake
# closure; Newton's target has the exact k-dependent ring symbol and the closure. Jumping straight to the target left the
# seed outside the basin (|R| stuck > 1). Stage 0 = the stepper's own boundary problem (seed is close), then walk
# (RING_S, WAKE_S) from (0, 0) to (1, 1), each stage seeded by the previous CONVERGED orbit; a failed step is halved.
_ls = SN.linsolve
def ls(*aa, **kw): kw['restart'] = 300; kw['maxiter'] = 3; return _ls(*aa, **kw)
SN.linsolve = ls
def phiref_of(x):
    o = S.unpack(x)[1]; w1 = np.fft.fft(o, axis=0)[1]/S.NT; rv = (-np.arange(S.Np)) % S.Np
    w1 = 0.5*(w1 + w1[:, rv]); return (w1/np.vdot(w1, w1).real).ravel()
def set_stage(r, w):
    S.RING_S = r; S.WAKE_S = w; S.set_wake(w > 0); spec_pc.PcHarm.WAKE_DEFAULT = (w > 0)
_resid0 = S.resid
def homotopy(x, ph, tol):
    """NEWTON HOMOTOPY (global Newton): solve H(y, s) = R(y) - (1 - s) R(x0) = 0 for s = 0 -> 1. At s = 0, y = x0 solves it
    exactly; each small step in s moves the solution a little, so plain Newton converges at every step (it starts inside
    its basin by construction). Used when direct Newton from the seed stalls (measured: |dx| ~ 3.4 accepted only at
    lambda <= 1/4, |R| 0.34 -> 0.21 in 3 iterations). The shift is a constant vector, so the Jacobian, the preconditioner
    and the phase row are unchanged."""
    R0 = _resid0(x, 'fixRe', 0.0, ph, RE).copy(); s_ = 0.0; ds = 0.2; y = x
    try:
        while s_ < 1.0 - 1e-12:
            sn = min(1.0, s_ + ds); S.resid = lambda z, *aa, **kw: _resid0(z, *aa, **kw) - (1.0 - sn)*R0
            yn, nr, _ = SN.newton(S, y, 'fixRe', 'harm', None, phiref=ph, Ret=RE, tol=(tol if sn >= 1.0 else 1e-7*max(1.0, np.abs(R0).max())),
                                  maxit=6, fix=True, verbose=False)
            ok = nr < (tol*10 if sn >= 1.0 else 1e-6*max(1.0, np.abs(R0).max()))
            log("   homotopy s=%.4f (ds=%.4f): |H|=%.2e %s" % (sn, ds, nr, "ok" if ok else "FAILED -> halving ds"))
            if ok: y, s_ = yn, sn; ds = min(0.5, ds*1.5)
            else:
                ds /= 2
                if ds < 1e-3: return y, np.inf
    finally:
        S.resid = _resid0
    return y, np.abs(_resid0(y, 'fixRe', 0.0, ph, RE)).max()
def solve(x, r, w, tol):
    set_stage(r, w); ph = phiref_of(x)
    log("stage ring=%.3f wake=%.3f: start |R|_inf = %.3e" % (r, w, np.abs(S.resid(x, 'fixRe', 0.0, ph, RE)).max()))
    xn, nr, _ = SN.newton(S, x, 'fixRe', 'harm', None, phiref=ph, Ret=RE, tol=tol, maxit=4, fix=True, verbose=True)
    if nr >= 1e-6:
        log("stage ring=%.3f wake=%.3f: direct Newton stalled (|R|=%.2e) -> Newton homotopy from the stage start" % (r, w, nr))
        xn, nr = homotopy(x, ph, tol)
    return xn, nr
path = [(r, 0.0) for r in (0.0, 0.25, 0.5, 0.75, 1.0)] + [(1.0, w) for w in (0.25, 0.5, 0.75, 1.0)]
x = SN.S_proj(S, xs); cur = None; i = 0
while i < len(path):
    r, w = path[i]; fst = os.path.join(HERE, "orbit65v5_N%d_K%d_r%.4f_w%.4f.npy" % (N, K, r, w))
    if os.path.exists(fst):
        x = np.load(fst); cur = (r, w); log("stage ring=%.3f wake=%.3f: reusing %s" % (r, w, fst)); i += 1; continue
    xn, nr = solve(x, r, w, 1e-10 if (r, w) == (1.0, 1.0) else 1e-8)
    if nr < 1e-6:
        x = xn; cur = (r, w); np.save(fst, x); i += 1
        Om = S.unpack(x)[3]; log("stage ring=%.3f wake=%.3f CONVERGED |R|=%.1e  Om=%.6f St=%.5f drag=%.6f"
                                 % (r, w, nr, Om, Om/np.pi, S.unpack(x)[2]))
    else:
        if cur is None: raise SystemExit("stage 0 (the stepper's own boundary problem) did not converge: |R|=%.2e -> seed is the problem, not the homotopy" % nr)
        mid = ((cur[0] + r)/2, (cur[1] + w)/2)
        if abs(mid[0] - cur[0]) + abs(mid[1] - cur[1]) < 1/64: raise SystemExit("homotopy step collapsed at ring=%.4f wake=%.4f" % (r, w))
        log("stage ring=%.3f wake=%.3f failed (|R|=%.1e): inserting midpoint ring=%.4f wake=%.4f" % (r, w, nr, *mid))
        path.insert(i, mid)
nr = np.abs(S.resid(x, 'fixRe', 0.0, phiref_of(x), RE)).max()
fo = os.path.join(HERE, "orbit65v5_N%d_K%d.npy" % (N, K)); np.save(fo, x)
p, o, D, Om, Re = S.unpack(x); oh = np.fft.fft(o, axis=0)/S.NT
log("FINAL (full problem) |R|_inf=%.2e  Om=%.8f  St=%.6f  drag=%.8f  |om_k| %s" % (nr, Om, Om/np.pi, D,
    ' '.join('%.1e' % np.abs(oh[k]).max() for k in range(K+1))))
log("PASS" if nr < 1e-10 else "NOT CONVERGED (saved anyway; rerun reuses the seed and every converged stage)")
