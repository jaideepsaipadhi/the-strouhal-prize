"""Re-polish the (symmetrised) orbit with Newton in the DEALIAS-PATCHED model, harmonic-coupled preconditioner 'harm2'.
Usage (in the run dir, after finish_orbit.sh has patched spec_core.py):
   python3 -u finish_orbit.py ORBIT.npy [N=72] [K=8] [pc=harm2] [maxit=6] [OUT.npy]
Reports |R|_inf (and where it lives: G/F x harmonic x {wall, interior, ring}), ||x - Sx||/||x||, St, drag; saves OUT
(default ORBIT_POL.npy; also ORBIT_FIXS.npy = P x before polishing) after EVERY iteration that lowers |R|."""
import sys, os, time, numpy as np
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.getcwd()); sys.path.insert(1, here)          # cwd's (patched) spec_core wins
import spec_core, spec_pc, spec_newton as SN, spec_pc2                 # spec_pc2 registers PCS['harm2']
a = sys.argv[1:]; fs = a[0]; N = int(a[1]) if len(a) > 1 else 72; K = int(a[2]) if len(a) > 2 else 8
pcn = a[3] if len(a) > 3 else 'harm2'; maxit = int(a[4]) if len(a) > 4 else 6
out = a[5] if len(a) > 5 else fs.replace('_FIXS', '').replace('.npy', '') + '_POL.npy'
RE = 65.0; t0 = time.time()
log = lambda *s: print("[%7.1fs]" % (time.time()-t0), *s, flush=True)
src = open(spec_core.__file__).read()
log("spec_core = %s  %s" % (spec_core.__file__, "DEALIAS-PATCHED" if "DEALIASED" in src else "*** UNPATCHED (harm2 needs the patch) ***"))
S = spec_core.Spec(N, N+1, K); S.set_conj(on=False)
S.RING_S = 1.0; S.WAKE_S = 1.0; S.set_wake(True); spec_pc.PcHarm.WAKE_DEFAULT = True
x = np.load(fs); assert len(x) == 2*S.nf + 3, "size mismatch: file %d vs Spec(%d,%d,%d) %d" % (len(x), N, N+1, K, 2*S.nf+3)

def phase(z):   # exactly as newton_ff2.py / symmetrise.py
    o = S.unpack(z)[1]; w1 = np.fft.fft(o, axis=0)[1]/S.NT; rv = (-np.arange(S.Np)) % S.Np
    w1 = 0.5*(w1 + w1[:, rv]); return (w1/np.vdot(w1, w1).real).ravel()

def report(z, lab, ph):
    R = S.resid(z, 'fixRe', 0.0, ph, RE); NT, Nx, Np, nf = S.NT, S.Nx, S.Np, S.nf
    sd = np.linalg.norm(z - SN.S_apply(S, z))/np.linalg.norm(z)
    log("%s: |R|_inf=%.3e |R|_2=%.3e  ||x-Sx||/||x||=%.2e  St=%.9f drag=%.9f  scal rows %s" % (lab, np.abs(R).max(),
        np.linalg.norm(R), sd, z[-2]/np.pi, z[-3], " ".join("%.1e" % abs(v) for v in R[-3:])))
    for nm, blk in (("G", R[:nf]), ("F", R[nf:2*nf])):
        B = np.abs(np.fft.fft(blk.reshape(NT, Nx, Np), axis=0)/NT)
        log("   %s by k (wall/int/ring): %s" % (nm, "  ".join("k%d %.0e/%.0e/%.0e" % (k, B[k][0].max(), B[k][1:-1].max(), B[k][-1].max()) for k in range(K+1))))
    return np.abs(R).max()

ph = phase(x)          # phase functional FIXED from the start iterate (as newton_ff2); saved alongside the orbit
report(x, "RAW (as saved by newton_ff2)", ph)
x = SN.S_proj(S, x)    # Fix(S) projection P = (x + Sx)/2   (26_FIXS.md; same as symmetrise.py)
np.save(fs.replace('.npy', '') + '_FIXS.npy', x)
nr = report(x, "SYMMETRISED", ph)
for it in range(maxit):
    xn, nrn, st = SN.newton(S, x, 'fixRe', pcn, None, phiref=ph, Ret=RE, tol=1e-12, maxit=1, fix=True, verbose=True)
    nrn = report(xn, "ITER %d" % it, ph)
    if nrn >= nr: log("no decrease (%.2e -> %.2e): %s; keeping previous iterate" % (nr, nrn, "rounding floor" if nr < 1e-9 else "NOT a floor -- inspect the rows above")); break
    x, nr = xn, nrn; np.save(out, x); np.save(out.replace('.npy', '_phiref.npy'), ph); log("saved %s (+_phiref)" % out)
    if nr < 1e-12: break
np.save(out, x); np.save(out.replace('.npy', '_phiref.npy'), ph)
log("FINAL |R|_inf=%.3e  ||x-Sx||/||x||=%.2e  St=%.10f drag=%.10f  -> %s  %s" % (nr, np.linalg.norm(x - SN.S_apply(S, x))/np.linalg.norm(x),
    x[-2]/np.pi, x[-3], out, "PASS(<1e-10)" if nr < 1e-10 else "NOT CONVERGED"))
