"""Fix(S) projection and equivariance check (26_FIXS.md).
S: y -> -y (phi -> -phi on the uniform phi nodes; theta = phi - a sin phi is odd) + tau -> tau + pi,
psi, om -> -(.)  [psi, om odd under reflection]; scalars (D, Om, Re) fixed.  Uses spec_newton.S_apply.
Usage:
  python3 symmetrise.py ORBIT.npy N K [Re=65] [OUT.npy]   project P=(x+Sx)/2, report ||x-Sx||/||x||, |R| before/after, save
  python3 symmetrise.py --test [N=24] [K=3]                  resid(Sx) vs S resid(x) on a random state
"""
import sys, os, numpy as np
for p in (os.path.dirname(os.path.abspath(__file__)), os.getcwd(), '/root/cyl/prod', '/workspace/orbit65v5'):
    if os.path.exists(os.path.join(p, 'spec_core.py')): sys.path.insert(0, p)
import spec_core, spec_newton as SN

def mk(N, K):
    S = spec_core.Spec(N, N+1, K); S.set_conj(on=False)
    S.RING_S = 1.0; S.WAKE_S = 1.0; S.set_wake(True)
    try:
        import spec_pc; spec_pc.PcHarm.WAKE_DEFAULT = True
    except Exception: pass
    return S

def phase(S, x):   # exactly as newton_ff2.py
    o = S.unpack(x)[1]; w1 = np.fft.fft(o, axis=0)[1]/S.NT; rv = (-np.arange(S.Np)) % S.Np
    w1 = 0.5*(w1 + w1[:, rv]); return (w1/np.vdot(w1, w1).real).ravel()

def rel(a, b): return np.linalg.norm(a - b)/np.linalg.norm(b)

if sys.argv[1] == '--test':
    a = sys.argv[2:]; N = int(a[0]) if a else 24; K = int(a[1]) if len(a) > 1 else 3
    S = mk(N, K); rng = np.random.default_rng(1)
    s = (S.NT, S.Nx, S.Np); sc = np.exp(-S.xi)[None, :, None]
    x = S.pack(rng.standard_normal(s)*sc, rng.standard_normal(s)*sc, 1.4, 0.45, 65.0)
    Sx = SN.S_apply(S, x)
    ph = phase(S, rng.standard_normal(S.nf) @ np.eye(1) if False else x)  # phase functional from x (not S-symm. state)
    # (a) phase functional invariance: <ph, w1(Sx)> = <ph, w1(x)>
    w = lambda y: np.fft.fft(S.unpack(y)[1], axis=0)[1].ravel()/S.NT
    print("phase: |<ph,w1(Sx)>-<ph,w1(x)>| = %.2e" % abs(np.vdot(ph, w(Sx)) - np.vdot(ph, w(x))))
    for md in ('fixRe', 'eps'):
        R = S.resid(x, md, 0.0, ph, 65.0); RS = S.resid(Sx, md, 0.0, ph, 65.0)
        e = rel(RS, SN.S_apply(S, R)); print("mode %-5s  ||resid(Sx)-S resid(x)||/||resid(x)|| = %.3e  (|R|max %.2e)" % (md, e, np.abs(R).max()))
    # (b) linear part: J(x) Sv = S J(x) v at a symmetric base point (FD, h=1e-6)
    xs = SN.S_proj(S, x); v = rng.standard_normal(len(x))*1e-0; v[-3:] = 0; h = 1e-6
    J = lambda b, d: (S.resid(b+h*d, 'fixRe', 0.0, ph, 65.0) - S.resid(b-h*d, 'fixRe', 0.0, ph, 65.0))/(2*h)
    print("J(xs) S v vs S J(xs) v: rel err %.3e" % rel(J(xs, SN.S_apply(S, v)), SN.S_apply(S, J(xs, v))))
    print("S^2 = I: %.1e" % rel(SN.S_apply(S, Sx), x))
else:
    a = sys.argv[1:]; fs = a[0]; N = int(a[1]); K = int(a[2]); RE = float(a[3]) if len(a) > 3 else 65.0
    out = a[4] if len(a) > 4 else fs.replace('.npy', '_FIXS.npy')
    S = mk(N, K); x = np.load(fs); Sx = SN.S_apply(S, x)
    print("||x-Sx||/||x|| = %.3e" % (np.linalg.norm(x - Sx)/np.linalg.norm(x)))
    ph = phase(S, x); R0 = np.abs(S.resid(x, 'fixRe', 0.0, ph, RE)).max()
    xp = SN.S_proj(S, x); ph2 = phase(S, xp); R1 = np.abs(S.resid(xp, 'fixRe', 0.0, ph2, RE)).max()
    print("|R| before %.3e  after %.3e ;  ||Pxp - xp|| = %.1e" % (R0, R1, np.linalg.norm(SN.S_apply(S, xp) - xp)))
    np.save(out, xp); print("saved", out)
