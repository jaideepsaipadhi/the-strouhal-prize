"""er_amp.py -- 126 §3: why a k=0 defect delta = 1e-3 gives XY/y = 4.3 (117 §2 / REFEREE 113-122).
k0n_cancel's mismatch is C = (L + delta)^{-1}, X = L^{-1}, L = lam - nu Lap + d1: an ABSOLUTE reaction defect.
At k = 0 the symbol floor is lam, so the RELATIVE operator defect is eps = ||C - X|| / ||X|| ~ delta/(lam + delta).
Claim tested: XY/y ~ c * eps * ||Yy||/||y|| * (loop transmission), i.e. the '4.3' is eps = 0.5 (delta = lam), not 1e-3.
Also reports eps_y := ||(C - X) y||_{S1} / ||X y||_{S1} measured on the ring (the quantity 117-R actually needs).
usage: python3 er_amp.py [N=256]   (< 2 min)"""
import sys, numpy as np
sys.path.insert(0, '/root/cyl/prod/final_proof/scripts')
import k0n_cancel as kc
N = int(sys.argv[1]) if len(sys.argv) > 1 else 256
kc.N = N; Lb = kc.Lb
x = (np.arange(N) - N//2)*(2*Lb/N); kc.X1, kc.X2 = np.meshgrid(x, x, indexing='ij'); kc.R = np.hypot(kc.X1, kc.X2) + 1e-300
k1 = 2*np.pi*np.fft.fftfreq(N, d=2*Lb/N); kc.K1, kc.K2 = np.meshgrid(k1, k1, indexing='ij'); kc.KK = kc.K1**2 + kc.K2**2
R = kc.R
R1, R2 = 2.0, 24.0; L = np.log(R2/R1); q = lambda f: R1*np.exp(f*L); rcp, rb = q(.8), q(.6)
bump = np.exp(-((kc.X1 - 1.0)**2 + (kc.X2 - 0.7)**2)/0.5)*(R < rb*0.9)
y = np.array([bump*(1 + 0.3*kc.X2), 0.5*bump*kc.X1]).astype(complex)
ring = (R >= rcp) & (R <= R2)
print(f"# er_amp N={N}  (k0n_cancel geometry R1=2, R2=24)")
print(f"{'case':>10s} {'delta':>7s} {'delta/lam':>9s} | {'eps_y(S1)':>9s} {'XY/y':>9s} {'XY/(y*eps_y)':>12s}")
for name, lam in (('k0 l=1e-1', 1e-1), ('k0 l=1e-2', 1e-2), ('k0 l=1e-3', 1e-3), ('k1', 1j*kc.OM), ('k4', 4j*kc.OM)):
    uX = kc.solve(y, lam)[0]
    for delta in (1e-4, 1e-3, 1e-2):
        uC = kc.solve(y, lam + delta)[0]
        eps = kc.nrm((uC - uX)*ring)/kc.nrm(uX*ring)
        o = kc.run(lam, delta)
        r = o['XYy']/o['y']
        print(f"{name:>10s} {delta:7.0e} {abs(delta/lam):9.2e} | {eps:9.2e} {r:9.2e} {r/eps:12.2e}", flush=True)

# --- zero-mode test: the torus K=0 mode carries (net force)/lam; the whole plane has no such mode.
if len(sys.argv) > 2 and sys.argv[2] == 'nozero':
    print("# re-run with the K=0 (mean-flow) mode of every Oseen solve removed (whole-plane-like; torus artefact test)")
    _solve = kc.solve
    def solve0(g, lam):
        u, p = _solve(g, lam); return np.array([u[0] - u[0].mean(), u[1] - u[1].mean()]), p
    kc.solve = solve0
    for name, lam in (('k0 l=1e-2', 1e-2), ('k0 l=1e-3', 1e-3), ('k0 l=1e-4', 1e-4)):
        uX = kc.solve(y, lam)[0]
        for delta in (1e-4, 1e-3):
            uC = kc.solve(y, lam + delta)[0]
            eps = kc.nrm((uC - uX)*ring)/kc.nrm(uX*ring)
            o = kc.run(lam, delta); r = o['XYy']/o['y']
            print(f"{name:>10s} {delta:7.0e} {abs(delta/lam):9.2e} | {eps:9.2e} {r:9.2e} {r/eps:12.2e}  [K=0 removed]", flush=True)

# --- box-size test: gain vs periodic box half-width Lb at fixed h (wake wrap-around artefact test)
if len(sys.argv) > 2 and sys.argv[2] == 'box':
    for Lb2, N2 in ((40.0, 256), (80.0, 512), (160.0, 1024)):
        kc.Lb, kc.N = Lb2, N2
        x = (np.arange(N2) - N2//2)*(2*Lb2/N2); kc.X1, kc.X2 = np.meshgrid(x, x, indexing='ij'); kc.R = np.hypot(kc.X1, kc.X2) + 1e-300
        k1 = 2*np.pi*np.fft.fftfreq(N2, d=2*Lb2/N2); kc.K1, kc.K2 = np.meshgrid(k1, k1, indexing='ij'); kc.KK = kc.K1**2 + kc.K2**2
        R = kc.R; bump = np.exp(-((kc.X1 - 1.0)**2 + (kc.X2 - 0.7)**2)/0.5)*(R < rb*0.9)
        y = np.array([bump*(1 + 0.3*kc.X2), 0.5*bump*kc.X1]).astype(complex); ring = (R >= rcp) & (R <= R2)
        for lam in (1e-2, 1e-3):
            uX = kc.solve(y, lam)[0]; uC = kc.solve(y, lam + 1e-4)[0]
            eps = kc.nrm((uC - uX)*ring)/kc.nrm(uX*ring); o = kc.run(lam, 1e-4); r = o['XYy']/o['y']
            print(f"Lb={Lb2:5.0f} lam={lam:.0e} delta=1e-4 | eps_y {eps:.2e}  XY/y {r:.2e}  gain {r/eps:.2e}", flush=True)
