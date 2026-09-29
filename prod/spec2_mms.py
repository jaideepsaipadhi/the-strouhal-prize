"""spec2_ MMS: closed-form psi, om in PHYSICAL polar (r, theta, t); exact F via sympy in (r,theta) -- the
map never enters the exact side, so the test checks the map metric terms independently."""
import numpy as np, sympy as sp, time, spec2_residual as S
r, th, t = sp.symbols('r th t', positive=True)
Om, Re, L = 0.8, 50.0, np.log(8.0); nu = 2/Re
psi = (r - 1/r)*sp.sin(th) + sp.exp(-(r-1)/3)*(sp.cos(Om*t)*sp.sin(th)**2 + 0.3*sp.sin(2*Om*t)*sp.cos(th))
om = sp.exp(-(r-1)/2)*(sp.sin(th) + 0.5*sp.cos(Om*t)*sp.cos(2*th)) + 0.2*sp.sin(Om*t+th)/r
lap = lambda f: sp.diff(f, r, 2) + sp.diff(f, r)/r + sp.diff(f, th, 2)/r**2
Fpsi = r**2*(lap(psi) + om)
Fom = nu*lap(om) - (sp.diff(psi, th)*sp.diff(om, r) - sp.diff(psi, r)*sp.diff(om, th))/r - sp.diff(om, t)
f = {k: sp.lambdify((r, th, t), v, 'numpy') for k, v in dict(psi=psi, om=om, Fpsi=Fpsi, Fom=Fom).items()}
a = lambda xi: S.a_default(xi)[0]
def mapped(g):
    return lambda xi, ph, tt: g(np.exp(xi) + 0*ph + 0*tt, ph - a(xi)*np.sin(ph) + 0*tt, tt + 0*xi + 0*ph).astype(complex)
rng = np.random.default_rng(0)
xs = rng.uniform(0, L, 7); ps = rng.uniform(0, 2*np.pi, 9); ts = rng.uniform(0, 2*np.pi/Om, 5)
X, P, T = np.meshgrid(xs, ps, ts, indexing='ij'); Rr = np.exp(X); TH = P - a(X)*np.sin(P)
Ep, Eo = f['Fpsi'](Rr, TH, T), f['Fom'](Rr, TH, T)
for Nx, M in [(12, 12), (20, 20), (28, 32), (40, 48)]:
    t0 = time.time()
    Cp = S.project(mapped(f['psi']), 2, Nx, M, L, Om); Co = S.project(mapped(f['om']), 2, Nx, M, L, Om)
    Fp, Fo = S.evaluate(Cp, Co, Om, Re, L, xs, ps, ts)
    print("Nx=%2d M=%2d  |Fpsi err|=%.2e (scale %.1e)  |Fom err|=%.2e (scale %.1e)  max|Im|=%.1e  %.1fs"
          % (Nx, M, np.abs(Fp-Ep).max(), np.abs(Ep).max(), np.abs(Fo-Eo).max(), np.abs(Eo).max(),
             max(np.abs(Fp.imag).max(), np.abs(Fo.imag).max()), time.time()-t0), flush=True)
