# we_mean: time-mean wake of the Re=65 orbit pol_k16 (k=0 harmonic + psi_base), Cartesian ubar, omegabar.
# r<=100: pol_k16 Galerkin field; r>100: Oseen far-wake continuation (drag F=Cd, Gaussian deficit + source
# potential), blended on [RB0,100]. Returns callables on arbitrary (x,y). IND (float).
import numpy as np, json, sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'gal'))
os.environ.setdefault('GAL_LIFT', '0')
import gal_core as gc
from scipy.interpolate import RegularGridInterpolator
NU = 2/65
POL = '/root/cyl/dnsval/pol_k16.npz'
CACHE = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'we_mean_cache.npz')
def load_polar(nr=700, nth=1024):
    if os.path.exists(CACHE):
        z = np.load(CACHE); return z['r'], z['th'], z['Ur'], z['Ut'], z['Z'], float(z['Om']), None
    d = np.load(POL, allow_pickle=True); meta = json.loads(str(d['meta']))
    s = meta['size']; size = '%d,%d,%d,%d' % (s['elems'], s['p'], s['M'], s['K'])
    C = gc._core_for(size); c, Om = gc.unpack_x(d['x'], size)
    r = np.concatenate([np.geomspace(1, 10, nr//2, endpoint=False), np.linspace(10, 100, nr - nr//2)])
    ur, ut, z, _ = C.fields(c, r); br, bt, bz, _ = C.base_fields(r)
    K, M = C.K, C.M
    th = 2*np.pi*np.arange(nth)/nth
    E = np.exp(1j*np.outer(C.mv, th))          # (2M+1, nth)
    f = lambda a: np.real(np.einsum('mr,mt->rt', a, E))
    Ur = f(ur[K] + br[K]); Ut = f(ut[K] + bt[K]); Z = f(z[K] + bz[K])
    np.savez(CACHE, r=r, th=th, Ur=Ur, Ut=Ut, Z=Z, Om=Om)
    return r, th, Ur, Ut, Z, Om, C
X0 = 61.0   # virtual origin fitted to pol_k16 axis deficit at x=99 (0.1766): wake is wider than laminar Oseen
def oseen_wake(x, y, F, x0=None):
    """Far wake: Gaussian deficit (momentum F, virtual origin -x0) for x>0 + source potential F/(2pi) grad ln r."""
    x0 = X0 if x0 is None else x0
    r2 = x*x + y*y + 1e-300
    xp = np.maximum(x, 1e-6) + x0; A = F/np.sqrt(4*np.pi*NU)
    e = np.exp(-y*y/(4*NU*xp)) * (x > 0)
    d = A/np.sqrt(xp)*e
    u1 = 1 - d + F*x/(2*np.pi*r2); u2 = -(y/(2*xp))*d + F*y/(2*np.pi*r2)
    om = -(d*y/(2*NU*xp))            # omega = d1u2 - d2u1 ~ -d2(-d) = d_y d
    return u1, u2, om
class Mean:
    def __init__(self, F=1.3909, RB0=80.0, R=100.0):
        r, th, Ur, Ut, Z, Om, C = load_polar()
        self.Om, self.F, self.RB0, self.R = Om, F, RB0, R
        thp = np.concatenate([th, [2*np.pi]])
        wrap = lambda A: np.concatenate([A, A[:, :1]], 1)
        self.iUr = RegularGridInterpolator((r, thp), wrap(Ur)); self.iUt = RegularGridInterpolator((r, thp), wrap(Ut))
        self.iZ = RegularGridInterpolator((r, thp), wrap(Z))
    def __call__(self, x, y):
        x = np.asarray(x, float); y = np.asarray(y, float)
        r = np.hypot(x, y); t = np.mod(np.arctan2(y, x), 2*np.pi)
        u1o, u2o, omo = oseen_wake(x, y, self.F)
        inside = (r >= 1) & (r <= self.R)
        rc = np.clip(r, 1, self.R); pts = np.stack([rc, t], -1)
        Ur = self.iUr(pts); Ut = self.iUt(pts); Z = self.iZ(pts)
        u1g = Ur*np.cos(t) - Ut*np.sin(t); u2g = Ur*np.sin(t) + Ut*np.cos(t)
        s = np.clip((r - self.RB0)/(self.R - self.RB0), 0, 1); s = s*s*(3 - 2*s)   # 0 inside RB0 -> 1 at R
        w = np.where(r > self.R, 1.0, s)
        u1 = np.where(inside, (1-w)*u1g + w*u1o, u1o); u2 = np.where(inside, (1-w)*u2g + w*u2o, u2o)
        om = np.where(inside, (1-w)*Z + w*omo, omo)
        return u1, u2, om
if __name__ == '__main__':
    m = Mean()
    y = np.linspace(-10, 10, 41)
    for X in (20., 50., 80., 99.):
        r, th, Ur, Ut, Z, Om, C = None, None, None, None, None, None, None
        pts = np.stack([np.hypot(X, y), np.mod(np.arctan2(y, X), 2*np.pi)], -1)
        Ur = m.iUr(pts); Ut = m.iUt(pts); t = pts[:, 1]
        u1g = Ur*np.cos(t) - Ut*np.sin(t)
        u1o, _, _ = oseen_wake(X, y, m.F)
        print('x=%g  deficit axis: pol %.4f  oseen %.4f | mom.deficit int(1-u1)dy pol %.4f oseen %.4f | max|diff| %.4f'
              % (X, 1-u1g[20], 1-u1o[20], np.trapezoid(1-u1g, y), np.trapezoid(1-u1o, y), abs(u1g-u1o).max()))
    print('Omega', m.Om)
