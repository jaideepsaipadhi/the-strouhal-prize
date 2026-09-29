"""(C8-ff-K) WITH THE RIESZ/BESSEL CANCELLATION KEPT -- the repair of ffk_major3.

ffk_major3.Gam bounded |grad G_z| by the SUM  lam[K_0(mu r) + sqrt2 K_1(mu r)], deliberately: its
docstring argues the harmonic kernel's cancellation "does not line up the same way" as the steady one.
It does line up, and discarding it costs a factor ~2 lam r IN THE WAKE, which is exactly what made the
weighted sup diverge like x_1^{0.074}.

THE EXACT GRADIENT IS A VECTOR DIFFERENCE:

    grad G_z(y) = (1/2pi) e^{lam y_1} [ lam K_0(mu r) e_1  -  mu K_1(mu r) yhat ],    yhat = y/r.

On the downstream axis yhat -> e_1, so the bracket is lam K_0(mu r) - mu K_1(mu r) = K_0[lam - mu K_1/K_0]
~ K_0 [ (lam - mu) - 1/(2r) ].  Two regimes, and BOTH are bounded:

  k = 0 : mu = lam EXACTLY, so the bracket is O(K_0/r) -- full cancellation, and the near term
          d sup|grad G| stays O(1) out to the wake width, killing the log.
  k >= 1: |lam - mu| ~ k Om (a gain of lam(1+sqrt2)/(k Om) = 75 at k=1, not the full 2 lam r), BUT the
          harmonic kernel decays exponentially at rate Re mu - lam = (k Om)^2/(2 lam), i.e. over
          1/0.0064 = 156 radii at k=1 -- which cuts the log off at a FIXED length instead of at the
          growing wake width.

So the near term must be built from the DIFFERENCE, never from the sum."""
import numpy as np
from scipy.special import kve
C_R = 1.0/(2*np.pi)

_ZMAX = 1e9   # scipy's kve returns nan beyond ~1e10; beyond _ZMAX the kernel is e^{-lam r}-negligible
def _kve(v, z):
    """kve with the far tail zeroed. |K_v(z)| ~ sqrt(pi/2z) e^{-z}, and these terms are multiplied by
    _ex <= 1, so setting them to 0 beyond _ZMAX changes the majorant by less than 1e-300 while removing
    scipy's nan."""
    import numpy as _np
    z = _np.asarray(z)
    big = _np.abs(z) > _ZMAX
    out = _np.zeros(z.shape, complex) if z.ndim else 0j
    zs = _np.where(big, 1.0, z)
    val = kve(v, zs)
    return _np.where(big, 0.0, val)


def mu_of(lam, kom):
    m = np.sqrt(lam*lam + 1j*kom + 0j)
    return m if m.real >= 0 else -m

def _ex(x1, r, lam, mu):
    """|e^{lam x1 - mu r}| computed with a MANIFESTLY NON-POSITIVE exponent.

    Writing it as exp(lam*x1 - mu*r) overflows for large x1 (lam*x1 = 1.25e8 at x1 = 1e7). Since
    Re mu >= lam, lam x1 - Re(mu) r = lam(x1 - r) - (Re mu - lam) r <= 0 always, so grouping it that
    way is both exact and safe."""
    return np.exp(lam*(x1 - r) - (mu.real - lam)*r)

def G0(x1, x2, lam, mu):
    r = np.maximum(np.hypot(x1, x2), 1e-12)
    return C_R*_ex(x1, r, lam, mu)*np.abs(_kve(0, mu*r))

def Gam(x1, x2, lam, mu):
    """|grad G_z| with the K_0/K_1 cancellation KEPT."""
    r = np.maximum(np.hypot(x1, x2), 1e-12)
    pre = C_R*_ex(x1, r, lam, mu)
    K0 = _kve(0, mu*r); K1 = _kve(1, mu*r)
    return pre*(np.abs(lam*K0 - mu*K1*(x1/r)) + np.abs(mu*K1)*np.abs(x2)/r)

def maj(x, lam, mu, Rbox, nr=900, nphi=360, ds=None):
    if ds is None: ds = np.logspace(-3.5, 4.5, 50)
    rho = np.logspace(-4.5, np.log10(Rbox), nr)
    phi = np.linspace(0, 2*np.pi, nphi+1)[:-1]
    RHO, PHI = np.meshgrid(rho, phi, indexing='ij')
    I = G0(x[0]-RHO*np.cos(PHI), x[1]-RHO*np.sin(PHI), lam, mu)
    ang = np.trapezoid(I, phi, axis=1)
    lr = np.log(rho)
    cum = np.concatenate([[0.0], np.cumsum(0.5*(ang[1:]+ang[:-1])*np.diff(lr))])
    tot = cum[-1]
    th = np.linspace(0, 2*np.pi, 65)[:-1]
    best = np.inf
    for d in ds:
        far = tot - np.interp(np.log(d), lr, cum)
        rr = np.linspace(0, d, 8)[1:]
        P1 = np.concatenate([[x[0]]] + [x[0]+r*np.cos(th) for r in rr])
        P2 = np.concatenate([[x[1]]] + [x[1]+r*np.sin(th) for r in rr])
        best = min(best, d*Gam(P1, P2, lam, mu).max() + far)
    return 0.5*G0(x[0], x[1], lam, mu) + C_R*best

def wsup(lam, kom, x2s=(0.3,0.6,1.2), verbose=False):
    mu = mu_of(lam, kom)
    xs = np.concatenate([-np.logspace(0,3,16), np.linspace(-0.9,-0.1,9),
                         np.linspace(0.1,0.9,9), np.logspace(0,6,31)])
    best, arg = 0.0, None
    for x2 in x2s:
        for x1 in xs:
            r = np.hypot(x1,x2)
            if r < 0.5: continue
            W = np.sqrt(1+lam*r)*np.sqrt(1+lam*(r-x1))
            v = W*maj((x1,x2), lam, mu, max(80.0, 5*abs(x1)))
            if v > best: best, arg = v, (x1,x2)
    return best, arg
