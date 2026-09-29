"""orbit65.py (v2) -- Re=65 spectral periodic orbit x-bar, end to end, once and for all.
Physical frame (no phase conjugation), exterior wake closure in resid + preconditioner, K=17 harmonics.
Stages:
  1. coarse continuation N0 x Np0, Re 50 -> 65, adaptive step (halves on failure, grows on easy success)
  2. prolong to N1, Newton at Re 65
  3. prolong to N2, Newton at Re 65  (resolution check: compares Om, C_D, harmonics with stage 2)
Every converged state is saved; rerunning with the same arguments reuses finished stages (resumable).
Usage:  PC_WORKERS=16 OMP_NUM_THREADS=4 python3 -u orbit65.py [K=17] [N0=48] [N1=64] [N2=80] [NC=32] [KC=6] | tee orbit65.log
v4: the Re 50->65 continuation runs at (NC, KC) (~10x cheaper per Newton); the full (N, K) grids are only solved at Re=65.
PC_WORKERS processes build the K+1 harmonic blocks in parallel, OMP_NUM_THREADS BLAS threads each
(PC_WORKERS * OMP_NUM_THREADS ~ cores). Memory ~ (K+1) * 16 * (Nx*(Np+1))^2 bytes at the finest N (~12 GB steady, budget ~40 GB peak at N=80, K=17).
PASS: |R|_inf < 1e-10 at every stage; |dOm|, |dC_D| between N1 and N2 < 1e-6; |om_K|/|om_1| < 1e-8."""
import sys, os, time, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import spec_core, spec_pc, spec_newton as SN
t0 = time.time()
def log(*a): print("[%8.1fs]" % (time.time()-t0), *a, flush=True)
arg = [int(a) for a in sys.argv[1:]]
K = arg[0] if len(arg) > 0 else 17
N0 = arg[1] if len(arg) > 1 else 48
N1 = arg[2] if len(arg) > 2 else 64
N2 = arg[3] if len(arg) > 3 else 80
NC = arg[4] if len(arg) > 4 else 32      # v4: the Re 50->65 walk runs on a CHEAP grid (NC, KC); the fine grids see Re=65 only
KC = arg[5] if len(arg) > 5 else 6
RE_T = 65.0
spec_pc.PcHarm.WAKE_DEFAULT = True

def mk(N, KK=None):
    S = spec_core.Spec(N, N + 1, K if KK is None else KK); S.set_conj(on=False); S.set_wake(True); return S

def phiref_of(S, x):
    """phase reference = the orbit's own first harmonic (transversality is all the phase row needs)"""
    o = S.unpack(x)[1]; w1 = np.fft.fft(o, axis=0)[1]/S.NT; rv = (-np.arange(S.Np)) % S.Np
    w1 = 0.5*(w1 + w1[:, rv]); return (w1/np.vdot(w1, w1).real).ravel()

def summary(S, x, tag):
    p, o, D, Om, Re = S.unpack(x); oh = np.fft.fft(o, axis=0)/S.NT
    hk = [np.abs(oh[k]).max() for k in range(S.K+1)]
    w1 = oh[1]
    cheb = np.abs(spec_core.cheb_coeffs(w1[None], 1)[0]).max(axis=1)
    four = np.abs(np.fft.fft(w1, axis=1)).max(axis=0); M = (S.Np-1)//2
    log("%s: Re=%.2f Om=%.8f St=%.6f C_D=%.8f" % (tag, Re, Om, Om/np.pi, D))
    log("   |om_k| k=0..K: %s" % ' '.join('%.1e' % h for h in hk))
    log("   k=1 tails: radial Cheb last3/max %s | angular Fourier |m|=M/max %.1e" %
        (' '.join('%.1e' % (c/cheb.max()) for c in cheb[-3:]), max(four[M], four[M+1])/four.max()))
    return Om, D, hk

def newton(S, x, phiref, Re, maxit=15):
    x = x.copy(); x[-1] = Re
    x, nr, st = SN.newton(S, x, 'fixRe', 'harm', None, phiref=phiref, Ret=Re, tol=1e-10, maxit=maxit, fix=True, verbose=True)
    if nr > 1e-10:   # stale preconditioner far from the solution: one fresh build, retry
        x, nr, st = SN.newton(S, x, 'fixRe', 'harm', None, phiref=phiref, Ret=Re, tol=1e-10, maxit=maxit, fix=True, verbose=True)
    return x, nr

# ---------------- stage 1: coarse continuation Re 50 -> 65
S = mk(NC, KC); f0 = os.path.join(HERE, "orbit65_K%d_N%d.npy" % (KC, NC))
if os.path.exists(f0):
    x = np.load(f0); log("stage 1: reusing", f0)
else:
    import glob
    done = sorted(glob.glob(f0.replace('.npy', '_Re*.npy')), key=lambda f: float(f.split('_Re')[-1][:-4]))
    X = np.load(os.path.join(HERE, "orbit_Re50_64x48_R100_K3.npy"))
    x = SN.S_proj(S, SN.Transfer(S, 64, 48).from_fd(X, 3))
    phiref = phiref_of(S, x)
    if done:                                   # resume a partial continuation
        x = np.load(done[-1]); Re = float(done[-1].split('_Re')[-1][:-4]); dRe = 3.0
        log("stage 1: resuming from", done[-1])
    else:
        Re, dRe = 50.0, 3.0
        x1, nr = newton(S, x, phiref, Re)
        if nr > 1e-8:                          # seed came from a different outer closure: converge closure-off first
            log("stage 1: direct Newton failed (|R|=%.1e); converging with the exterior closure OFF first" % nr)
            S.set_wake(False); spec_pc.PcHarm.WAKE_DEFAULT = False
            x1, nr = newton(S, x, phiref, Re)
            S.set_wake(True); spec_pc.PcHarm.WAKE_DEFAULT = True
            if nr > 1e-8: raise SystemExit("stage 1: no convergence at Re=50 even without the closure (|R|=%.1e)" % nr)
            x1, nr = newton(S, x1, phiref, Re)
            if nr > 1e-8: raise SystemExit("stage 1: closure-on Newton failed from the closure-off orbit (|R|=%.1e)" % nr)
        x = x1
        np.save(f0.replace('.npy', '_Re%.2f.npy' % Re), x)
    summary(S, x, "N%d/K%d" % (NC, KC))
    while Re < RE_T - 1e-12:
        Rt = min(RE_T, Re + dRe)
        xt, nr = newton(S, x, phiref, Rt)
        if nr > 1e-8:
            dRe /= 2; log("   step to Re=%.3f failed (|R|=%.1e): step -> %.3f" % (Rt, nr, dRe))
            if dRe < 0.1: raise SystemExit("stage 1: continuation stalled at Re=%.3f" % Re)
            continue
        x, Re = xt, Rt; summary(S, x, "N%d/K%d" % (NC, KC))
        np.save(f0.replace('.npy', '_Re%.2f.npy' % Re), x)
        dRe = min(dRe*1.5, 5.0)
    np.save(f0, x)

# ---------------- stage 1b: Re=65 lift to the full harmonic count and N0 (one Newton, close seed)
res = {}
for N in (N0, N1, N2):
    S2 = mk(N); fN = os.path.join(HERE, "orbit65_K%d_N%d.npy" % (K, N))
    if os.path.exists(fN):
        x2 = np.load(fN); log("stage N%d: reusing" % N, fN)
    else:
        x2 = spec_core.prolong(S, x, S2)
        x2, nr = newton(S2, x2, phiref_of(S2, x2), RE_T)
        if nr > 1e-8: raise SystemExit("stage N%d: Newton failed at Re 65 (|R|=%.1e)" % (N, nr))
        np.save(fN, x2)
    np.save(fN.replace('.npy', '_phiref.npy'), phiref_of(S2, x2))
    fr = np.abs(S2.resid(x2, 'fixRe', 0.0, phiref_of(S2, x2), RE_T)).max()   # fresh residual at the saved state
    log("N%d FINAL |R|_inf (fresh evaluation) = %.2e" % (N, fr))
    res[N] = summary(S2, x2, "N%d FINAL" % N) + (fr,)
    S, x = S2, x2

(Om1, D1, h1, r1), (Om2, D2, h2, r2) = res[N1], res[N2]
log("RESOLUTION CHECK N%d vs N%d: dOm=%.2e dC_D=%.2e |om_K|/|om_1|=%.1e" % (N1, N2, abs(Om1-Om2), abs(D1-D2), h2[K]/h2[1]))
ok = abs(Om1-Om2) < 1e-6 and abs(D1-D2) < 1e-6 and h2[K]/h2[1] < 1e-8 and max(r1, r2) < 1e-10
log("NOTE: m=0 exterior row exact; m!=0 exterior is the U=1 Oseen model (certificate handles it via T_R)")
log("PASS" if ok else "NOT PASS: raise N2 or K and rerun (finished stages are reused)")
