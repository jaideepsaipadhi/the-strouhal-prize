"""Measure the Newton step at the FF seed instead of guessing (usage, in orbit65v5/):
   python3 -u diag_newton.py SEED.npy [N=72] [K=8] [gtol=1e-6]
Reports (1) where the residual lives: row family x harmonic x radial band, (2) the linear-solve accuracy,
(3) a line profile |R(x+lam dx)| (inf AND 2-norm) against the Newton model (1-lam)|R|."""
import sys, os, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import spec_core, spec_pc, spec_newton as SN
a = sys.argv[1:]; fs = a[0]; N = int(a[1]) if len(a) > 1 else 72; K = int(a[2]) if len(a) > 2 else 8
gtol = float(a[3]) if len(a) > 3 else 1e-6; RE = 65.0; t0 = time.time()
S = spec_core.Spec(N, N+1, K); S.set_conj(on=False)
S.RING_S = 1.0; S.WAKE_S = 1.0; S.set_wake(True); spec_pc.PcHarm.WAKE_DEFAULT = True
x = SN.S_proj(S, np.load(fs)); NT, Nx, Np, nf = S.NT, S.Nx, S.Np, S.nf
o = S.unpack(x)[1]; w1 = np.fft.fft(o, axis=0)[1]/NT; rv = (-np.arange(Np)) % Np
w1 = 0.5*(w1 + w1[:, rv]); ph = (w1/np.vdot(w1, w1).real).ravel()
res = lambda z: S.resid(z, 'fixRe', 0.0, ph, RE)
r = S.r; bands = [("wall", r <= 1.0), ("1<r<3", (r > 1) & (r < 3)), ("3-30", (r >= 3) & (r < 30)), ("30-99", (r >= 30) & (r < 99.9)), ("ring", r >= 99.9)]
def where(R, lab):
    print("  %s: |R|inf=%.3e |R|2=%.3e  scalars(last 3)=%s" % (lab, np.abs(R).max(), np.linalg.norm(R), " ".join("%.1e" % abs(v) for v in R[-3:])))
    for nm, blk in (("G", R[:nf]), ("F", R[nf:2*nf])):
        B = np.fft.fft(blk.reshape(NT, Nx, Np), axis=0)/NT
        rows = []
        for k in range(K+1):
            rows.append(" ".join("%.1e" % np.abs(B[k][m]).max() for _, m in bands))
        print("    %s  max|.| by harmonic k (cols: %s)" % (nm, " | ".join(b for b, _ in bands)))
        for k in range(K+1): print("      k=%d  %s" % (k, rows[k]))
R0 = res(x); where(R0, "SEED")
pc = SN.PCS['harm'](S, None, x, 'fixRe', 0.0, ph); print("[%.0fs] preconditioner built" % (time.time()-t0), flush=True)
dx, info, rel = SN.linsolve(S, pc, x, R0, 'fixRe', 0.0, ph, RE, True, gtol=gtol, restart=300, maxiter=6)
print("[%.0fs] linsolve gtol=%.0e: info=%d its=%d rel=%.2e |dx|inf=%.3e  scalar steps dD,dOm,dRe = %s" % (time.time()-t0, gtol, info, SN.linsolve.its, rel, np.abs(dx).max(), " ".join("%.2e" % v for v in dx[-3:])), flush=True)
p0, o0, *_ = S.unpack(x); pd, od, *_ = S.unpack(dx)
print("  |dx| by field, max over (t,r,theta): psi %.2e (|psi| %.2e)  om %.2e (|om| %.2e); om-step by band: %s" % (np.abs(pd).max(), np.abs(p0).max(), np.abs(od).max(), np.abs(o0).max(), " ".join("%s %.1e" % (b, np.abs(od[:, m]).max()) for b, m in bands)))
print("  line profile (model: (1-lam) x seed norm):")
n0i, n02 = np.abs(R0).max(), np.linalg.norm(R0)
for lam in (1e-3, 1e-2, 3e-2, 0.1, 0.25, 0.5, 0.75, 1.0):
    Rl = res(SN.S_proj(S, x + lam*dx))
    print("    lam=%.3f  |R|inf %.3e (model %.3e, ratio %.2f)   |R|2 %.3e (model %.3e, ratio %.2f)" % (lam, np.abs(Rl).max(), (1-lam)*n0i, np.abs(Rl).max()/max((1-lam)*n0i, 1e-300), np.linalg.norm(Rl), (1-lam)*n02, np.linalg.norm(Rl)/max((1-lam)*n02, 1e-300)), flush=True)
where(res(SN.S_proj(S, x + dx)), "AFTER FULL STEP")
print("[%.0fs] done" % (time.time()-t0))
