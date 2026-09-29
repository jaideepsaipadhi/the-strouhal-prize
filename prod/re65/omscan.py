"""omscan.py -- pick the seed frequency by MINIMISING THE RESIDUAL instead of from zero-crossing periods.

Why: the Newton step from the current seed asks for dOm ~ -0.043..-0.052 (Om 0.469 -> ~0.42) and is strongly
nonlinear in Om (full step raises |R|; best damped step only 0.34 -> 0.25). The seed's Om came from the median of
jittery crossing periods (13.06..14.35 and one 10.64), so it can easily be off by ~10%. Here: resume the stepper from
its checkpoint, record W time units of states, then for each trial Om project the record onto harmonics over the
largest whole number of trial periods that fits, build the seed, and evaluate the stage-0 (and full) residual.
The Om with the smallest residual becomes the new seed (old seed kept as *_old_omscan.npy).

Usage (in orbit65v5/):  OMP_NUM_THREADS=64 python3 -u omscan.py [N=72] [K=8] [W=70] [Omlo=0.40] [Omhi=0.48] [nOm=17]"""
import sys, os, time, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import spec_core, spec_newton as SN, tstep65
a = sys.argv[1:]
N = int(a[0]) if len(a) > 0 else 72; K = int(a[1]) if len(a) > 1 else 8; W = float(a[2]) if len(a) > 2 else 70.0
Omlo = float(a[3]) if len(a) > 3 else 0.40; Omhi = float(a[4]) if len(a) > 4 else 0.48; nOm = int(a[5]) if len(a) > 5 else 17
RE = 65.0; dt = 0.01; t00 = time.time()
def log(*s): print("[%7.1fs]" % (time.time()-t00), *s, flush=True)
S = spec_core.Spec(N, N+1, K); S.set_conj(on=False)
ck = os.path.join(HERE, "orbit65v5_ckpt_N%d.npz" % N); fs = os.path.join(HERE, "orbit65v5_seed_N%d_K%d.npy" % (N, K))
c = np.load(ck); psi, om, om_m, a_n, a_m = c['psi'], c['om'], c['om_m'], c['a_n'], c['a_m']; D = float(c['D']); t0 = float(c['t'])
log("resumed stepper state t=%.1f  ring D=%.5f ; recording %.0f time units" % (t0, D, W))
st = tstep65.Stepper(S, RE, dt); log("LU built in %.1fs" % st.tbuild)
ns = int(round(W/dt)); P = np.empty((ns, S.Nx, S.Np)); O = np.empty((ns, S.Nx, S.Np)); Dd = np.empty(ns)
for s in range(ns):
    P[s], O[s], Dd[s] = psi, om, st.drag(om)
    psi, om_new = st.step(om, om_m, a_n, a_m, D)
    om_m, om = om, om_new; a_m, a_n = a_n, st.adv(psi, om)
    if s % 2000 == 0: log("   recorded %d/%d steps" % (s, ns))
log("recorded; mean drag over window %.5f" % Dd.mean())
tt = np.arange(ns)*dt
o0 = None
def seed_at(Om):
    T = 2*np.pi/Om; m = int(np.floor((ns-1)*dt/T)); nuse = int(round(m*T/dt))       # whole periods (nearest step)
    w = np.ones(nuse); w[0] = w[-1] = 0.5                                                 # trapezoid over [0, m T]
    ph = np.exp(-1j*np.outer(S.kt, Om*tt[:nuse]))*w[None, :]
    Ph = np.tensordot(ph, P[:nuse], axes=(1, 0))/w.sum(); Oh = np.tensordot(ph, O[:nuse], axes=(1, 0))/w.sum()
    p = np.real(np.fft.ifft(Ph, axis=0))*S.NT; o = np.real(np.fft.ifft(Oh, axis=0))*S.NT
    return SN.S_proj(S, S.pack(p, o, float((Dd[:nuse]*w).sum()/w.sum()), Om, RE)), m
def resid_of(x, r, wk):
    S.RING_S = r; S.WAKE_S = wk; S.set_wake(wk > 0)
    o_ = S.unpack(x)[1]; w1 = np.fft.fft(o_, axis=0)[1]/S.NT; rv = (-np.arange(S.Np)) % S.Np
    w1 = 0.5*(w1 + w1[:, rv]); ph = (w1/np.vdot(w1, w1).real).ravel()
    return np.abs(S.resid(x, 'fixRe', 0.0, ph, RE)).max()
best = None
print("     Om      St     periods   |R| stage0   |R| full")
for Om in np.linspace(Omlo, Omhi, nOm):
    x, m = seed_at(Om); r0 = resid_of(x, 0.0, 0.0); r1 = resid_of(x, 1.0, 1.0)
    print("  %.5f  %.4f    %3d      %.3e   %.3e" % (Om, Om/np.pi, m, r0, r1), flush=True)
    if best is None or r0 < best[0]: best = (r0, Om, x)
# refine around the best by golden section on stage-0 residual
lo, hi = max(Omlo, best[1] - (Omhi-Omlo)/(nOm-1)), min(Omhi, best[1] + (Omhi-Omlo)/(nOm-1)); g = (np.sqrt(5)-1)/2
for _ in range(12):
    m1, m2 = hi - g*(hi-lo), lo + g*(hi-lo)
    if resid_of(seed_at(m1)[0], 0, 0) < resid_of(seed_at(m2)[0], 0, 0): hi = m2
    else: lo = m1
Omb = 0.5*(lo+hi); xb, m = seed_at(Omb); r0 = resid_of(xb, 0, 0); r1 = resid_of(xb, 1, 1)
log("BEST Om=%.6f  St=%.5f (published ~0.141)  periods used %d  |R| stage0 %.3e  full %.3e" % (Omb, Omb/np.pi, m, r0, r1))
rold = resid_of(SN.S_proj(S, np.load(fs)), 0, 0) if os.path.exists(fs) else np.inf
if r0 >= rold:
    log("NOT replacing the seed: best scan residual %.3e is not below the current seed's %.3e" % (r0, rold)); sys.exit(0)
if not os.path.exists(fs.replace('.npy', '_old_omscan.npy')) and os.path.exists(fs): os.replace(fs, fs.replace('.npy', '_old_omscan.npy'))
np.save(fs, xb); log("new seed saved to %s (stage-0 residual %.3e -> %.3e)" % (fs, rold, r0))
