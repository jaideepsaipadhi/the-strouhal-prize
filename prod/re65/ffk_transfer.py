"""(C8-ff-K): transfer the K1-K3 Oseen kernel constants to the k-th temporal harmonic, uniformly in k.

Each temporal harmonic of the periodic problem solves (Delta - 2 lam d_1 - i k om) u - grad p = -f.
Taking the divergence gives Delta p = div f, so THE PRESSURE KERNEL IS k-INDEPENDENT. All k-dependence
sits in the scalar kernel

    G_z(x) = (1/2pi) e^{lam x_1} K_0(mu r),     mu = sqrt(lam^2 + i k om),   Re mu > 0.

Everything below rests on three elementary facts, each checked here rather than asserted:

  (F1)  Re mu >= lam            -- so the harmonic kernel decays AT LEAST as fast as the steady one.
  (F2)  |mu| / Re mu <= sqrt(2) -- the feared sqrt(k om) growth in grad G_z is bounded RELATIVE to Re mu.
  (F3)  t |-> t K_1(t r) is decreasing on t>0 for each fixed r > 0, and t |-> K_0(t r) likewise.

Together with |K_nu(w)| <= K_nu(Re w) for Re w > 0 they give, POINTWISE and for every k,

    |G_z|      <=  G_0                     (constant 1)
    |grad G_z| <=  sqrt(2) * (envelope of |grad G_0|)   (constant sqrt(2))

so the WEIGHTED sups K1, K2 and the G-part of K3 -- which are sups against the FIXED k=0 anisotropic
weight h^{1/2}_{1/2} = (1+lam r)^{1/2} (1+lam s)^{1/2}, s = r(1-cos th) -- transfer with constants
(1, sqrt(2)). No new weighted analysis is needed: pointwise domination against a FIXED weight is
inherited by the sup. That is the whole content, and it is why the space X can be taken k-independent.
"""
import numpy as np
from scipy.special import kv, k0, k1, kve

def mu_of(lam, kom):
    return np.sqrt(lam**2 + 1j*kom)

def check(lam=1.0, koms=None, rs=None):
    if koms is None: koms = np.concatenate([[0.0], np.logspace(-3, 6, 400)])
    if rs   is None: rs   = np.logspace(-4, 3, 300)
    mu = mu_of(lam, koms); muR = mu.real
    f1 = (muR - lam).min()
    f2 = (np.abs(mu)/muR).max()
    print('(F1) min(Re mu - lam)            = %+.3e   (need >= 0)'      % f1)
    print('(F2) max(|mu| / Re mu)           = %.6f     (need <= %.6f)' % (f2, np.sqrt(2)))
    # |K_nu(w)| <= K_nu(Re w)
    worst0 = worst1 = -np.inf
    for r in rs:
        w = mu*r
        worst0 = max(worst0, (np.abs(kv(0, w)) - kv(0, w.real)).max())
        worst1 = max(worst1, (np.abs(kv(1, w)) - kv(1, w.real)).max())
    print('     max(|K_0(mu r)| - K_0(Re mu r)) = %+.3e   (need <= 0)' % worst0)
    print('     max(|K_1(mu r)| - K_1(Re mu r)) = %+.3e   (need <= 0)' % worst1)
    # (F3) monotonicity of t -> t K_1(t r) and t -> K_0(t r)
    t = np.logspace(-3, 4, 4000)
    bad3a = bad3b = -np.inf
    for r in (1e-3, 1e-2, 0.1, 1.0, 10.0, 100.0):
        g = t*k1(t*r); bad3a = max(bad3a, np.diff(g).max())
        h = k0(t*r);   bad3b = max(bad3b, np.diff(h).max())
        del g, h
    print('(F3) max increase of t K_1(t r)  = %+.3e   (need <= 0)' % bad3a)
    print('     max increase of K_0(t r)    = %+.3e   (need <= 0)' % bad3b)
    # the two domination statements, tested directly
    dom0 = dom1 = -np.inf
    for r in rs:
        dom0 = max(dom0, (np.abs(kv(0, mu*r)) - k0(lam*r)).max())                    # |G_z| <= G_0
        dom1 = max(dom1, (np.abs(mu*kv(1, mu*r)) / (np.sqrt(2)*lam*k1(lam*r))).max())# |mu K_1| <= sqrt2 lam K_1
    print()
    print('DOMINATION  max(|K_0(mu r)| - K_0(lam r))            = %+.3e   (need <= 0)' % dom0)
    print('DOMINATION  max |mu K_1(mu r)| / (sqrt2 lam K_1(lam r)) = %.6f   (need <= 1)' % dom1)
    return f1 >= -1e-14 and f2 <= np.sqrt(2)+1e-12 and worst0 <= 1e-14 and worst1 <= 1e-14 \
           and bad3a <= 1e-12 and bad3b <= 1e-12 and dom0 <= 1e-14 and dom1 <= 1+1e-12

if __name__ == '__main__':
    ok = True
    for lam in (0.5, 1.0, 12.5, 25.0):    # lam = 1/(2 nu) = Re/4 -> 12.5 at Re=50, 25 at Re=100
        print('=== lam = %g ===' % lam); ok &= check(lam); print()
    print('ALL CHECKS PASS' if ok else 'SOME CHECK FAILED')

# ---------------------------------------------------------------------------------------------
# SHARPENING: the sqrt(2) above is an artefact of splitting |mu| K_1(Re mu r) into (|mu|/Re mu) times
# (Re mu) K_1(Re mu r). Tested end-to-end the constant appears to be 1. Check that directly, and check
# the genuinely harder object: the tensor is E^{(z)}_ij = delta_ij G_z - d_i d_j Psi with Delta Psi = G_z,
# so the second term is a RIESZ-TYPE operator applied to G_z. Pointwise domination |G_z| <= G_0 does NOT
# automatically survive a singular integral, so that term needs its own k-uniform check.
def sharp(lam=12.5, koms=None, rs=None):
    if koms is None: koms = np.concatenate([[0.0], np.logspace(-3, 7, 600)])
    if rs   is None: rs   = np.logspace(-5, 3, 400)
    mu = mu_of(lam, koms)
    # K_1(lam r) UNDERFLOWS for large lam r, so form the ratio with the exponentially scaled kve:
    #   |mu K_1(mu r)| / (lam K_1(lam r)) = (|mu| kve(1,mu r))/(lam kve(1,lam r)) * exp(-(Re mu - lam) r)
    # every factor of which is computed without overflow or underflow.
    worst = -np.inf; arg = None
    for r in rs:
        rat = (np.abs(mu*kve(1, mu*r))/(lam*kve(1, lam*r)))*np.exp(-(mu.real-lam)*r)
        i = int(np.nanargmax(rat))
        if rat[i] > worst: worst, arg = rat[i], (r, koms[i])
    print('SHARP  max |mu K_1(mu r)| / (lam K_1(lam r)) = %.8f   at r=%.3e, k*om=%.3e' % (worst, *arg))
    return worst

def riesz(lam=12.5, kom=0.0, L=40.0, N=1024):
    """Weighted sup of d_i d_j Psi, Delta Psi = G_z, computed spectrally on a periodic box.
    Symbol of d_i d_j Psi is  xi_i xi_j / (|xi|^2 (|xi|^2 + 2 i lam xi_1 + i k om)).
    Compared against the SAME fixed k=0 weight h^{1/2}_{1/2}."""
    x = (np.arange(N)-N//2)*(2*L/N); X, Y = np.meshgrid(x, x, indexing='ij')
    kx = 2*np.pi*np.fft.fftfreq(N, d=2*L/N); KX, KY = np.meshgrid(kx, kx, indexing='ij')
    # do NOT use inf as the zero-mode sentinel: inf*(complex) puts NaN in the imaginary part.
    # Mask the zero mode explicitly instead.
    K2 = KX**2 + KY**2; zm = (K2 == 0); K2 = np.where(zm, 1.0, K2)
    den = K2 + 2j*lam*KX + 1j*kom
    r = np.hypot(X, Y); s = r - X
    w = np.sqrt(1+lam*r)*np.sqrt(1+lam*s)          # the FIXED k=0 anisotropic weight
    out = {}
    for (i, Ki) in (('1',KX), ('2',KY)):
        for (j, Kj) in (('1',KX), ('2',KY)):
            sym = (Ki*Kj)/(K2*den); sym[zm] = 0.0
            f = np.fft.fftshift(np.fft.ifft2(sym))*(N/(2*L))**2
            m = r > 0.5                              # exclude the origin cell: kernel is singular there
            out[i+j] = float(np.max(np.abs(f[m])*w[m]))
    return out

if __name__ == '__main__':
    print(); print('--- sharpening the grad constant ---'); sharp()
    print(); print('--- Riesz term: weighted sup vs k, same fixed weight ---')
    base = None
    for kom in (0.0, 0.4, 4.0, 40.0, 400.0, 4000.0):
        o = riesz(kom=kom)
        if base is None: base = o
        print('  k*om=%8.1f   ' % kom + '  '.join('|d%sd%sPsi|w=%.4f (x%.3f)' % (a[0],a[1],v,v/base[a])
                                                   for a, v in sorted(o.items())))
