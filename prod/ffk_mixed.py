"""MIXED REPRESENTATION for the harmonic Oseen kernel: partial Fourier transform in x1 only.

Claim:  Ghat_z(xi1, x2) = int G_z(x1,x2) e^{-i xi1 x1} dx1 = e^{-|x2| gam} / (2 gam),
        gam(xi1) = sqrt(xi1^2 + 2 i lam xi1 + i k om),  Re gam > 0.

Derivation: G_z = (1/2pi) e^{lam x1} K_0(mu r), mu^2 = lam^2 + i k om. Then
   int e^{lam x1} K_0(mu r) e^{-i xi1 x1} dx1 = int K_0(mu sqrt(x1^2+x2^2)) e^{i p x1} dx1,  p = -(xi1 + i lam),
and the classical formula int K_0(a sqrt(y^2+b^2)) e^{i p y} dy = (pi/sqrt(a^2+p^2)) e^{-|b| sqrt(a^2+p^2)}
gives mu^2 + p^2 = lam^2 + i k om + (xi1 + i lam)^2 = xi1^2 + 2 i lam xi1 + i k om = gam^2.  The (1/2pi)(pi)
leaves 1/(2 gam).

This is the representation in which the WHOLE tensor is elementary: in (xi1, x2) the xi2-integral is done
by residues, with simple poles at xi2 = +- i|xi1| (from |xi|^2) and xi2 = +- i gam (from D), so every entry
is a combination of e^{-|xi1||x2|} and e^{-gam|x2|}. No majorant, no CZ bound -- the actual structure.
"""
import numpy as np
from scipy.special import kv

def gam(xi1, lam, kom):
    g = np.sqrt(xi1**2 + 2j*lam*xi1 + 1j*kom)
    return np.where(g.real < 0, -g, g)          # principal branch with Re gam > 0

def Ghat_closed(xi1, x2, lam, kom):
    g = gam(xi1, lam, kom)
    return np.exp(-abs(x2)*g)/(2*g)

def Ghat_quad(xi1, x2, lam, kom, X=60.0, n=400001):
    """direct 1-D quadrature of the definition"""
    mu = np.sqrt(lam**2 + 1j*kom)
    x1 = np.linspace(-X, X, n)
    r  = np.hypot(x1, x2)
    G  = (1/(2*np.pi))*np.exp(lam*x1)*kv(0, mu*r)     # NOTE: e^{lam x1} K_0(mu r) grows upstream? no:
    # K_0(mu r) ~ e^{-mu r}, and r >= |x1|, so e^{lam x1 - mu r} decays both ways for Re mu > lam... at
    # x2 != 0 it is integrable; guard against overflow by working with the scaled form:
    from scipy.special import kve
    G  = (1/(2*np.pi))*np.exp(lam*x1 - mu.real*r)*kve(0, mu*r)*np.exp(-1j*mu.imag*r)
    return np.trapezoid(G*np.exp(-1j*xi1*x1), x1)

if __name__ == '__main__':
    lam = 12.5
    print('%8s %8s %8s   %-24s %-24s %10s' % ('k*om','xi1','x2','closed form','quadrature','rel err'))
    for kom in (0.0, 4.0, 40.0):
        for xi1 in (-3.0, -0.16, 0.5, 7.0):
            for x2 in (0.3, 1.5):
                a = Ghat_closed(np.array([xi1]), x2, lam, kom)[0]
                b = Ghat_quad(xi1, x2, lam, kom)
                e = abs(a-b)/max(abs(a),1e-300)
                print('%8.1f %8.2f %8.2f   %-24s %-24s %10.2e'
                      % (kom, xi1, x2, '%+.6e%+.6ej'%(a.real,a.imag), '%+.6e%+.6ej'%(b.real,b.imag), e))
