"""Prolong an orbit from the old spec_core grid onto a SpecSE grid and Newton-solve it there (pc 'harmse').
   python3 -u se_newton.py ORBIT.npy N_old K  E Ne Np [amap=const] [a0=0.3] [maxit=8] [OUT.npy]
Old grid: spec_core.Spec(N_old, N_old+1, K). New grid: SpecSE([Ne]*E, Np, K, default_breaks(E), basis='r').
Mode fixRe at Re = 65, WAKE on, phase functional frozen from the prolonged start (as finish_orbit.py).
Saves OUT (default ORBIT_SE<E>x<Ne>_Np<Np>.npy) + OUT_phiref.npy after every step that lowers |R|; prints St/drag."""
import sys, os, time, numpy as np
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.getcwd()); sys.path.insert(1, here)
import spec_core_se as SE, spec_core, spec_pc, spec_newton as SN     # SE first: it finds spec_core
a = sys.argv[1:]; fs = a[0]; N0, K, E, Ne, Np = map(int, a[1:6])
amap = a[6] if len(a) > 6 else 'const'; a0 = float(a[7]) if len(a) > 7 else 0.3
maxit = int(a[8]) if len(a) > 8 else 8
out = a[9] if len(a) > 9 else fs.replace('.npy', '') + '_SE%dx%d_Np%d.npy' % (E, Ne, Np)
RE = 65.0; t0 = time.time(); log = lambda *s: print("[%7.1fs]" % (time.time()-t0), *s, flush=True)
S0 = spec_core.Spec(N0, N0+1, K); S0.set_conj(on=False)
S = SE.SpecSE([Ne]*E, Np, K, basis='r', amap=amap, a0=a0)
for T in (S0, S):
    T.RING_S = 1.0; T.WAKE_S = 1.0; T.set_wake(True)
spec_pc.PcHarm.WAKE_DEFAULT = True
x0 = np.load(fs); assert len(x0) == 2*S0.nf + 3
x = SN.S_proj(S, SE.prolong(S0, x0, S))
log("SE grid: E=%d Ne=%d Nx=%d Np=%d K=%d map=%s a0=%g breaks=%s  n=%d" % (E, Ne, S.Nx, Np, K, amap, a0,
    np.round(S.rb, 3).tolist(), len(x)))
def phase(z):
    o = S.unpack(z)[1]; w1 = np.fft.fft(o, axis=0)[1]/S.NT; rv = (-np.arange(S.Np)) % S.Np
    w1 = 0.5*(w1 + w1[:, rv]); return (w1/np.vdot(w1, w1).real).ravel()
ph = phase(x); np.save(out.replace('.npy', '_phiref.npy'), ph)
R = S.resid(x, 'fixRe', 0.0, ph, RE)
log("prolonged start: |R|_inf=%.3e St=%.9f drag=%.9f" % (np.abs(R).max(), x[-2]/np.pi, x[-3]))
best = np.abs(R).max()
for it in range(maxit):
    xn, nr, steps = SN.newton(S, x, 'fixRe', 'harmse', None, 0.0, ph, RE, tol=1e-11, maxit=1, fix=True)
    log("step %d: |R|_inf=%.3e St=%.9f drag=%.9f" % (it, nr, xn[-2]/np.pi, xn[-3]))
    if nr >= best: log("no decrease: stop"); break
    best, x = nr, xn; np.save(out, x)
    if nr < 1e-11: break
log("done: %s |R|=%.3e" % (out, best))
