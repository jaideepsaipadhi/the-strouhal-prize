"""Sandbox test of spec_pc2 ('harm2') vs spec_pc ('harm'): GMRES iterations for DF(x) dx = -F(x) at a state with
genuine k != 0 content.  usage: python3 test_pc2.py [N=24] [K=3] [amp=1.0] [gtol=1e-8]"""
import sys, os, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
if os.environ.get('SPEC_CORE_DIR'): sys.path.insert(0, os.environ['SPEC_CORE_DIR'])   # e.g. a dir holding the PATCHED spec_core
for p in ('/workspace/orbit65v5', '/root/cyl/prod'):
    if os.path.exists(os.path.join(p, 'spec_core.py')): sys.path.append(p)
import spec_core, spec_pc, spec_newton as SN, spec_pc2
print("spec_core:", spec_core.__file__, "(dealias-patched)" if "DEALIASED" in open(spec_core.__file__).read() else "(UNPATCHED)")
a = sys.argv[1:]; N = int(a[0]) if a else 24; K = int(a[1]) if len(a) > 1 else 3
amp = float(a[2]) if len(a) > 2 else 1.0; gtol = float(a[3]) if len(a) > 3 else 1e-8
S0 = spec_core.Spec(24, 25, 2); S = spec_core.Spec(N, N+1, K)
for s in (S0, S): s.set_conj(on=False); s.RING_S = 1.0; s.WAKE_S = 1.0; s.set_wake(True)
spec_pc.PcHarm.WAKE_DEFAULT = True
src = [p for p in (os.environ.get('TEST_STATE', ''), '/root/cyl/prod/orbit65_N24_Np25_K2.npy', 'orbit65_N24_Np25_K2.npy') if p and os.path.exists(p)]
if src:
    x = spec_core.prolong(S0, np.load(src[0]), S)                  # old Re=50 N24/K2 orbit (not a zero of today's model)
else:                                                               # synthetic state with genuine k = 1, 2 content
    tau = 2*np.pi*np.arange(S.NT)/S.NT; Rg = S.r[None, :, None]; Th = S.theta[None]; tt = tau[:, None, None]; E1 = np.exp(-S.xi)[None, :, None]
    x = S.pack((Rg - 1/Rg)*np.sin(Th) + 0*tt + 2*E1*np.cos(Th)*np.cos(tt) + 0.5*E1*np.sin(2*Th)*np.cos(2*tt),
               -8*E1*np.sin(Th) + 0*tt + 4*E1*np.cos(Th)*np.sin(tt) + E1*np.sin(Th)*np.cos(2*tt), 1.4, 0.43, 65.0)
print("test state:", src[0] if src else "synthetic")
p, o, D, Om, Re = S.unpack(x); mp, mo = p.mean(0), o.mean(0)
x = S.pack(mp + amp*(p - mp), mo + amp*(o - mo), D, Om, 65.0)   # amp scales the k != 0 content
x = SN.S_proj(S, x)
o = S.unpack(x)[1]; H = np.abs(np.fft.fft(o, axis=0)/S.NT).max((1, 2))
print("state N=%d K=%d amp=%.2f  max|om_k| k=0..K: %s" % (N, K, amp, " ".join("%.2e" % v for v in H[:K+1])))
w1 = np.fft.fft(o, axis=0)[1]/S.NT; rv = (-np.arange(S.Np)) % S.Np; w1 = 0.5*(w1 + w1[:, rv]); ph = (w1/np.vdot(w1, w1).real).ravel()
R = S.resid(x, 'fixRe', 0.0, ph, 65.0); print("|F(x)|=%.2e  n=%d" % (np.abs(R).max(), len(x)))
SN.PCS['harm_dl'] = lambda S_, T_, x_, m_, e_, p_: spec_pc.PcHarm(S_, T_, x_, m_, e_, p_, 50.0, xi='exact', parity=True, dealias=True)
for name in ('harm', 'harm_dl', 'harm2'):
    t = time.time(); pc = SN.PCS[name](S, None, x, 'fixRe', 0.0, ph); tb = time.time()-t
    for rs in ((60, 300) if name != 'harm2' else (60,)):
        if name != 'harm2' and os.environ.get('ONLY2'): continue
        t = time.time(); dx, info, rel = SN.linsolve(S, pc, x, R, 'fixRe', 0.0, ph, 65.0, True, gtol=gtol, restart=rs, maxiter=4)
        print("  %-5s restart=%3d: its=%4d info=%d rel=%.1e  (build %.1fs, solve %.1fs)" % (name, rs, SN.linsolve.its, info, rel, tb, time.time()-t), flush=True)
