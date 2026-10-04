"""35_STREET_PHASE sandbox: coefficient counts for a Lamb-Oseen Karman street, with / without phase removal.
python3 phase_street_exp.py row|twod [sigma0] [c_s] [GROW (1 = diffusive core growth, 0 = frozen cores)]       each part < 60 s (twod: default KS=1,2,4,8,16,25 ~55 s; env KS=... to choose).
Counting rule (as 33): count = coefficients needed so the tail max|c_n| < 1e-12 * max|omega_k| (global max, harmonic k).
Model harmonic k (coefficient of e^{ik tau}; exact time-Fourier coefficient of a lambda-periodic street of Gaussian =
Lamb-Oseen vortices, rows at y=+-h/2 staggered by lambda/2, convecting at c):
   om_k = env(x) (Gam/(pi s^2)) (s sqrt(pi)/lam) e^{-(pi k s/lam)^2} [e^{-(y-h/2)^2/s^2} - (-1)^k e^{-(y+h/2)^2/s^2}] e^{-ik P(x)}
   lam = 2 pi c_inf/Om (forced by the period), s(x)^2 = s0^2 + 4 nu softplus(x - x_f)/c_inf (diffusive core growth),
   P(x) = Om int dx/c(x) with the TRUE ramp (x_on=3, width 2) -- deliberately not the demodulation ramp (x_on=4, width 1.5).
Variants: RAW (no demod); DEM (S with the true c_inf); DEM+-1%, +-5% (c_s mis-set); ACC = street accelerating
c(x) = c_inf(1 - 0.15 e^{-(x-x_f)/10}) demodulated with constant c_inf.
"""
import numpy as np, sys, time
from scipy.fft import dct
from scipy.special import erf
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from phase_street import StreetPhase

GROW = 1.0; nu = 2/65; Om = 0.437; TOL = 1e-12; h = 2.6; x_f = 4.0; Gam = 1.0


def ramp(x, x_on, wd):
    u = (x - x_on)/wd; return wd*(u*(1 + erf(u))/2 + np.exp(-u*u)/(2*np.sqrt(np.pi)))


def truephase(x, c_inf, acc):
    P = Om/c_inf*ramp(x, 3.0, 2.0)
    if acc:  # extra phase from c(x) = c_inf(1 - 0.15 e^{-(x-x_f)/10}):  1/c ~ (1 + 0.15 e^{..})/c_inf, integrated
        P = P + Om/c_inf*0.15*10*(1 - np.exp(-np.maximum(x - x_f, 0)/10))*(1 + erf((x - 3)/2))/2
    return P


def street(k, x, y, s0, c_inf, acc=False):
    lam = 2*np.pi*c_inf/Om
    sp = np.logaddexp(0, x - x_f); s2 = s0**2 + GROW*4*nu*sp/c_inf
    env = 0.5*(1 + np.tanh((x - x_f)/1.5))
    amp = env*Gam/(np.pi*s2)*np.sqrt(np.pi*s2)/lam*np.exp(-(np.pi*k)**2*s2/lam**2)
    rows = np.exp(-(y - h/2)**2/s2) - (-1)**k*np.exp(-(y + h/2)**2/s2)
    return amp*rows*np.exp(-1j*k*truephase(x, c_inf, acc))


def gauss_pts(n, a, b):
    t = np.cos(np.pi*(np.arange(n) + .5)/n); return a + (b - a)*(1 - t)/2


def ncheb(v, scale, axis=0):
    c = dct(v, type=2, axis=axis)/v.shape[axis]
    a = np.abs(c)
    if a.ndim > 1: a = a.max(axis=1)
    idx = np.nonzero(a > TOL*scale)[0]; return (idx[-1] + 1) if len(idx) else 1


def variants(c_inf):
    return [('RAW', None), ('DEM', c_inf), ('+1%', c_inf*1.01), ('-1%', c_inf*0.99), ('+5%', c_inf*1.05), ('-5%', c_inf*0.95)]


def row(s0=0.4, c_inf=0.85):
    """1-D: along the upper street row y = h/2, x in [x_on, 100]; single Chebyshev vs 8-unit elements, k = 1..25."""
    print('== ROW y=h/2, x in [4,100]: Chebyshev count, single interval | 12 elements of length 8  (s0=%.2f c=%.2f lam=%.2f)'
          % (s0, c_inf, 2*np.pi*c_inf/Om))
    br = np.r_[4.0, np.arange(12, 101, 8.)]
    print('  k  ' + ''.join('%-13s' % n for n, _ in variants(c_inf)) + 'ACC(c(x) accel)')
    for k in list(range(1, 11)) + [12, 14, 16, 18, 20, 22, 25]:
        xx = np.linspace(4, 100, 40001); scale = np.abs(street(k, xx, h/2, s0, c_inf)).max()
        res = []
        for acc, vs in [(False, variants(c_inf)), (True, [('ACC', c_inf)])]:
            for name, cs in vs:
                SP = None if cs is None else StreetPhase(Om, cs, 4.0, 1.5)
                def f(x): v = street(k, x, h/2, s0, c_inf, acc); return v if SP is None else v*np.exp(-1j*k*SP.S(x))
                n1 = None
                for n in (256, 1024, 4096):
                    m = ncheb(f(gauss_pts(n, 4, 100)), scale)
                    if m < 0.8*n: n1 = m; break
                ne = 0
                for i in range(len(br) - 1):
                    for n in (64, 256, 1024):
                        m = ncheb(f(gauss_pts(n, br[i], br[i+1])), scale)
                        if m < 0.8*n: break
                    ne += m
                res.append('%4s/%-4d    ' % (n1 if n1 else '>4k', ne))
        print(' %2d  ' % k + ''.join(res))


def twod(s0=0.4, c_inf=0.85, ks=(1, 2, 4, 8, 12, 16, 20, 25)):
    """2-D on the 33 design: 15 radial Chebyshev elements x uniform theta Fourier. N_tot = sum of per-element counts
    (max over theta modes), Np = angular modes needed over all r."""
    br = np.r_[1, 1.5, 2.5, 4, np.arange(12, 101, 8.)]
    M, nr = 2048, 192
    th = 2*np.pi*np.arange(M)/M; mm = np.minimum(np.arange(M), M - np.arange(M))
    R = np.concatenate([gauss_pts(nr, br[i], br[i+1]) for i in range(len(br) - 1)])
    X = R[:, None]*np.cos(th)[None]; Y = R[:, None]*np.sin(th)[None]
    print('== 2-D, 15 r-elements x uniform theta (M=%d, %d pts/elem), s0=%.2f c=%.2f: N_tot / Np' % (M, nr, s0, c_inf))
    print('  k  ' + ''.join('%-12s' % n for n, _ in variants(c_inf)))
    for k in ks:
        t = time.time(); F = street(k, X, Y, s0, c_inf); scale = np.abs(F).max(); out = []
        for name, cs in variants(c_inf):
            G = F if cs is None else F*np.exp(-1j*k*StreetPhase(Om, cs, 4.0, 1.5).S(X))
            ntot, npm = 0, 1
            for i in range(len(br) - 1):
                blk = G[i*nr:(i+1)*nr]
                C = np.fft.fft(dct(blk, type=2, axis=0)/nr, axis=1)/M
                a = np.abs(C); ar = a.max(1); idx = np.nonzero(ar > TOL*scale)[0]
                n = (idx[-1] + 1) if len(idx) else 1; ntot += n if n < 0.8*nr else 10**4
                at = a.max(0); ok = at > TOL*scale
                if ok.any(): npm = max(npm, 2*mm[ok].max() + 1)
            out.append('%5s/%-5d ' % (ntot if ntot < 10**4 else 'sat', npm))
        print(' %2d  ' % k + ''.join(out) + ' [%.1fs]' % (time.time() - t))


if __name__ == '__main__':
    part = sys.argv[1] if len(sys.argv) > 1 else 'row'
    s0 = float(sys.argv[2]) if len(sys.argv) > 2 else 0.4
    c = float(sys.argv[3]) if len(sys.argv) > 3 else 0.85
    if len(sys.argv) > 4: GROW = float(sys.argv[4]); print('  core growth factor GROW=%g' % GROW)
    import os
    KS = tuple(int(v) for v in os.environ.get('KS', '1,2,4,8,16,25').split(','))
    t = time.time(); row(s0, c) if part == 'row' else twod(s0, c, KS); print('  (%.1f s)' % (time.time() - t))
