"""diag72.py -- diagnose why Newton stalls on the saved seed (stage 0 = stepper's own boundary problem).
Usage (in orbit65v5/):  PC_WORKERS=9 OMP_NUM_THREADS=7 python3 -u diag72.py MODE [N=72] [K=8] [seedfile]
  MODE resid  : where the residual lives (rows x region x harmonic), stage 0 and full problem       (~10 s)
  MODE blocks : size of each diagonal-block inverse ||D_k^-1|| (is the k=1 block near-singular?)   (~PC build + 1 min)
  MODE pc     : preconditioner error factor rho(I - J P^-1), where that error lives, GMRES history  (~PC build + 5-15 min)"""
import sys, os, time, numpy as np, scipy.sparse.linalg as spla
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import spec_core, spec_pc, spec_newton as SN
mode = sys.argv[1]; N = int(sys.argv[2]) if len(sys.argv) > 2 else 72; K = int(sys.argv[3]) if len(sys.argv) > 3 else 8
seedf = sys.argv[4] if len(sys.argv) > 4 else "orbit65v5_seed_N%d_K%d.npy" % (N, K)
RE = 65.0; t00 = time.time()
def log(*a): print("[%7.1fs]" % (time.time()-t00), *a, flush=True)
S = spec_core.Spec(N, N+1, K); S.set_conj(on=False)
def stage(r, w): S.RING_S = r; S.WAKE_S = w; S.set_wake(w > 0); spec_pc.PcHarm.WAKE_DEFAULT = (w > 0)
x = SN.S_proj(S, np.load(seedf))
o = S.unpack(x)[1]; w1 = np.fft.fft(o, axis=0)[1]/S.NT; rv = (-np.arange(S.Np)) % S.Np
w1 = 0.5*(w1 + w1[:, rv]); ph = (w1/np.vdot(w1, w1).real).ravel()
R = lambda y: S.resid(y, 'fixRe', 0.0, ph, RE)
NT, Nx, Np, nf = S.NT, S.Nx, S.Np, S.nf
log("seed %s: N=%d K=%d unknowns=%d  Om=%.5f St=%.4f drag=%.4f" % (seedf, N, K, len(x), x[-2], x[-2]/np.pi, x[-3]))

def breakdown(r, tag):
    print("  %s: |R|_inf=%.3e  scalar rows (drag, phase, Re) = %s" % (tag, np.abs(r).max(), ' '.join('%.1e' % abs(v) for v in r[-3:])))
    for name, blk in (("G (psi) rows", r[:nf]), ("F (omega) rows", r[nf:2*nf])):
        b = np.abs(np.fft.fft(blk.reshape(NT, Nx, Np), axis=0)/NT)
        print("    %-15s max by harmonic k=0..%d: %s" % (name, K, ' '.join('%.1e' % b[q].max() for q in range(K+1))))
        print("    %-15s max by region: wall %.1e | interior %.1e | outer ring %.1e" % ("", b[:, 0].max(), b[:, 1:-1].max(), b[:, -1].max()))

def Jmv(xx, v):
    vf = v.copy(); vf[-3:] = 0; nv = np.abs(vf).max(); out = np.zeros(len(xx))
    if nv > 0:
        t = 0.1*max(1.0, np.abs(xx).max())/nv; out += (R(xx + t*vf) - R(xx - t*vf))/(2*t)   # exact: resid quadratic in fields
    for c in range(3):
        if v[-3+c] != 0:
            h = 1e-4*max(1.0, abs(xx[-3+c])); e = np.zeros(len(xx)); e[-3+c] = h; out += v[-3+c]*(R(xx+e) - R(xx-e))/(2*h)
    return out

def build_pc():
    t = time.time(); pc = spec_pc.PcHarm(S, None, x, 'fixRe', 0.0, ph, RE, xi='exact', parity=True)
    log("preconditioner built in %.1fs" % (time.time()-t)); return pc

if mode == 'resid':
    stage(0.0, 0.0); breakdown(R(x), "STAGE 0 (steady ring symbol, no wake closure)")
    stage(1.0, 0.0); breakdown(R(x), "exact ring symbol, no wake closure")
    stage(1.0, 1.0); breakdown(R(x), "FULL problem")
elif mode == 'blocks':
    stage(0.0, 0.0); pc = build_pc(); rng = np.random.default_rng(0)
    for k in range(K+1):
        v = rng.standard_normal(2*Nx*Np) + 1j*rng.standard_normal(2*Nx*Np)
        for it in range(12):
            z = pc._bsolve(k, v); g = np.linalg.norm(z)/np.linalg.norm(v); v = z/np.linalg.norm(z)
        zz = v.reshape(2, Nx, Np); ep, eo = np.linalg.norm(zz[0]), np.linalg.norm(zz[1])
        print("  k=%d  ||D_k^-1|| ~ %.3e   (its worst direction: psi %.2f / omega %.2f of norm; omega peak at radius node %d of %d)"
              % (k, g, ep/(ep+eo), eo/(ep+eo), int(np.argmax(np.abs(zz[1]).max(1))), Nx-1), flush=True)
elif mode == 'pc':
    stage(0.0, 0.0); pc = build_pc()
    Pr = lambda y: SN.S_proj(S, pc.solve(y))
    v = SN.S_proj(S, np.random.default_rng(1).standard_normal(len(x)))
    for it in range(20):
        w = v - Jmv(x, Pr(v)); rho = np.linalg.norm(w)/np.linalg.norm(v); v = SN.S_proj(S, w/np.linalg.norm(w))
    log("rho(I - J P^-1) ~ %.3f   (<1: good preconditioner; >1: worse than none in its worst direction)" % rho)
    breakdown(v - Jmv(x, Pr(v)), "where the preconditioner error lives (worst direction)")
    b = SN.S_proj(S, -R(x)); hist = []; t = time.time()
    A = spla.LinearOperator((len(x),)*2, matvec=lambda y: Jmv(x, Pr(y)))
    def cb(rk):
        hist.append(rk)
        if len(hist) % 25 == 0: log("   GMRES step %4d  rel residual %.2e  (%.2fs/step)" % (len(hist), rk, (time.time()-t)/len(hist)))
    spla.gmres(A, b, rtol=1e-6, restart=600, maxiter=1, callback=cb, callback_type='pr_norm')
    h = np.array(hist); f = lambda tol: (int(np.argmax(h < tol)) + 1) if (h < tol).any() else None
    log("GMRES steps to 1e-1 / 1e-2 / 1e-3 / 1e-6: %s / %s / %s / %s  (of %d)" % (f(1e-1), f(1e-2), f(1e-3), f(1e-6), len(h)))
elif mode == 'step':
    # one Newton step at a chosen stage: WHERE is the big |dx| (scalars? which harmonic? time-shift direction?)
    r_ = float(sys.argv[5]) if len(sys.argv) > 5 else 0.0; w_ = float(sys.argv[6]) if len(sys.argv) > 6 else 0.0
    stage(r_, w_); pc = build_pc(); Rx = R(x); log("stage ring=%.2f wake=%.2f  |R|=%.3e" % (r_, w_, np.abs(Rx).max()))
    dx, info, rel = SN.linsolve(S, pc, x, Rx, 'fixRe', 0.0, ph, RE, True, gtol=1e-6, restart=300, maxiter=3)
    log("GMRES its=%d rel=%.1e  |dx|_inf=%.3e" % (SN.linsolve.its, rel, np.abs(dx).max()))
    print("  scalar parts of dx: dD=%.3e  dOm=%.3e  dRe=%.1e   (Om=%.5f)" % (dx[-3], dx[-2], dx[-1], x[-2]))
    for name, blk in (("psi", dx[:nf]), ("omega", dx[nf:2*nf])):
        b = np.abs(np.fft.fft(blk.reshape(NT, Nx, Np), axis=0)/NT)
        print("  d%-5s max by harmonic k=0..%d: %s | by region wall %.1e interior %.1e ring %.1e" % (name, K,
              ' '.join('%.1e' % b[q].max() for q in range(K+1)), b[:, 0].max(), b[:, 1:-1].max(), b[:, -1].max()))
    # overlap with the time-shift direction d/dtau x (the orbit's phase symmetry) and with the seed itself
    p0, o0 = S.unpack(x)[:2]; tsh = np.concatenate([S.dtau(p0).ravel(), S.dtau(o0).ravel()])
    dfl = dx[:2*nf]; cos = abs(np.dot(dfl, tsh))/(np.linalg.norm(dfl)*np.linalg.norm(tsh))
    print("  |cos(dx, d/dtau x)| = %.3f   ||dx_fields||/||x_fields|| = %.3f" % (cos, np.linalg.norm(dfl)/np.linalg.norm(x[:2*nf])))
    for lam in (1.0, 0.5, 0.25, 0.1, 0.03, 0.01):
        print("  |R(x + %.2f dx)| = %.3e" % (lam, np.abs(R(SN.S_proj(S, x + lam*dx))).max()), flush=True)
else:
    print(__doc__)
