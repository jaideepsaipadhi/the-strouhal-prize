"""33 sandbox: coefficients needed to reach TOL (relative to the harmonic's own max) for model orbit fields,
current basis (Cheb in xi on [0,ln100] x Fourier in warped phi) vs proposals. ~30-60 s. INDICATIVE."""
import numpy as np, scipy.fft as F, sys, time
sys.path.insert(0, '/root/cyl/prod'); import spec_core as sc
nu, Om, Uc, TOL = 2/65, 0.436, 0.85, 1e-12
L = np.log(100.)
def lobatto(n, a, b): x = np.cos(np.pi*np.arange(n+1)/n); return a + (b-a)*(1-x)/2
def cheb_coef(f, axis=0):                          # f on Lobatto pts (n+1) -> Chebyshev coefs
    n = f.shape[axis]-1; c = F.dct(f, type=1, axis=axis)/n
    return c
def need(c, axis, tol=TOL, m=None):                 # modes needed so that tail < tol*m (m = global field max)
    a = np.abs(c); a = a.max(axis=1-axis) if a.ndim == 2 else a
    m = a.max() if m is None else m; idx = np.nonzero(a > tol*m)[0]; return idx[-1]+1 if len(idx) else 1
def need_fourier(f, tol=TOL, m=None):              # f[:, phi] -> Np = 2M+1 needed
    c = np.abs(F.fft(f, axis=1))/f.shape[1]; a = c.max(0); n = len(a); m = a.max() if m is None else m
    k = np.abs(np.fft.fftfreq(n, 1/n)); sel = k[a > tol*m]; return int(2*sel.max()+1) if len(sel) else 1
def amap(xi): return 1 - sc.delta(xi)
def grid_current(xi, nph, warp=True):
    ph = 2*np.pi*np.arange(nph)/nph; a = amap(xi)[:, None] if warp else 0*xi[:, None]
    th = ph[None] - a*np.sin(ph)[None]; r = np.exp(xi)[:, None]; return r, th
# ---------- model fields (harmonic k, physical frame) ----------
xs, s0, h = 3.0, 0.45, 1.2                        # street onset, core, half-spacing (lambda ~ 2*pi*Uc/Om ~ 12.2)
def street(r, th, k, Phi=None, Ucp=Uc):
    x, y = r*np.cos(th), r*np.sin(th); d = np.maximum(x-xs, 0)
    sig = np.sqrt(s0**2 + 4*nu*d/Uc); onset = sc.Spec._S((x-xs)/4.0)
    g = lambda yy: np.exp(-yy**2/(2*sig**2))/sig
    env = np.exp(-(k*Om*sig/Ucp)**2/2)*onset*(g(y-h) - (-1)**k*g(y+h))
    ph = k*Om*d/Ucp if Phi is None else k*(Om*d/Ucp - Phi(x, y))
    return env*np.exp(1j*ph)
def wake0(r, th):                                   # k=0 Gaussian wake width sqrt(nu x)
    x, y = r*np.cos(th), r*np.sin(th); d = np.maximum(x, 0)+1e-9
    return sc.Spec._S(x/2.0)*y/d*np.exp(-y**2*Uc/(4*nu*d))/np.sqrt(d)
def stokes(r, th, k):
    dk = np.sqrt(2*nu/(k*Om)); z = (r-1)/dk
    return np.exp(-(1+1j)*z)*(np.sin(th) + .5*np.sin(2*th) + .2*np.sin(3*th))
def count(fun, xis, nph=2048, warp=True):         # xis: list of element intervals in xi
    NR, NP = 0, 0; fs = []
    for (a, b) in xis:
        n = 1024; xi = lobatto(n, a, b); r, th = grid_current(xi, nph, warp); fs.append(fun(r, th))
    gm = max(np.abs(f).max() for f in fs)
    for f in fs: NR += need(cheb_coef(f, 0), 0, m=gm); NP = max(NP, need_fourier(f, m=gm))
    return NR, NP
t0 = time.time(); lnr = np.log
single = [(0, L)]
elems = [(0, lnr(1.15)), (lnr(1.15), lnr(1.6)), (lnr(1.6), lnr(3)), (lnr(3), lnr(6))] + \
        [(lnr(6+ (100-6)*i/8), lnr(6+(100-6)*(i+1)/8)) for i in range(8)]     # r-uniform elements in the wake
print("# STREET harmonic k: [N_xi single, Np]  |  conj exact  |  conj Uc 5% off | 12 elements | 12 elem+conj")
PhiX = lambda x, y: Om*np.maximum(x-xs, 0)/Uc
PhiB = lambda x, y: Om*np.maximum(x-xs, 0)/(1.05*Uc)
for k in [1, 2, 4, 8, 16]:
    A = count(lambda r, t: street(r, t, k), single)
    B = count(lambda r, t: street(r, t, k, PhiX), single)
    C = count(lambda r, t: street(r, t, k, PhiB), single)
    D = count(lambda r, t: street(r, t, k), elems)
    E = count(lambda r, t: street(r, t, k, PhiX), elems)
    amp = np.exp(-(k*Om*s0/Uc)**2/2)
    print(f"k={k:2d} amp~{amp:.1e}  cur {A}  conj {B}  conj5% {C}  elem {D}  elem+conj {E}", flush=True)
print("# angular map test at street, k=4, conj: warp(current) vs no warp:",
      count(lambda r, t: street(r, t, 4, PhiX), single, warp=True), count(lambda r, t: street(r, t, 4, PhiX), single, warp=False))
print("# k=0 wake:", "cur", count(wake0, single), "elem", count(wake0, elems))
print("# STOKES wall layer k: N_xi single | wall element [1,1.15] + rest | Np")
for k in [1, 2, 8, 16, 30]:
    A = count(lambda r, t: stokes(r, t, k), single)
    B = count(lambda r, t: stokes(r, t, k), [(0, lnr(1.15)), (lnr(1.15), lnr(1.6)), (lnr(1.6), L)])
    print(f"k={k:2d} delta={np.sqrt(2*nu/(k*Om)):.3f} single {A}  3-elem {B}", flush=True)
print("time %.1fs" % (time.time()-t0))
