"""276: kernel constants of the weighted-L4 flux slot (Lemma 276.1). scipy quadrature (float, IND-grade; closed forms exact).
Unsteady-Stokes resolvent (lam - nu Lap)^{-1} P at lam = i k Om, q = sqrt(lam/nu), c = 1/(2 pi nu q^2) = 1/(2 pi lam):
  E = A I + B nn,  A = c(q^2 K0 - 1/r^2 + q K1/r),  B = c(2/r^2 - 2q K1/r - q^2 K0)   (E = G I - Hess(Lap^{-1} G), G = K0(qr)/(2 pi nu))
  A' = c(-q^3 K1 + 2/r^3 - q^2 K0/r - 2q K1/r^2),  B' = c(-4/r^3 + 2q^2 K0/r + 4q K1/r^2 + q^3 K1)
  |grad E|_F^2 = |A'+B'|^2 + |A'|^2 + 2|B/r|^2   (rotation invariant; evaluated at n = e1)
  C4St(k) = ( int_0^inf (Wb |grad E|_F)^{4/3} 2 pi r dr )^{3/4},   Wb = sqrt((1+r)(1+2r)) >= W  (12's W, s <= 2r)
  q1(k)   = int_0^inf Wb |q K1(qr)|/(2 pi nu) 2 pi r dr        (drift: d_1 u is div-free -> scalar kernel only)
  C4Os = C4St/(1 - q1);  CH2 = 2/nu (symbol bound).
Checks printed: small-r and large-r asymptotics of |grad E|_F.
usage: python3 flux276.py K1 [K2 ...]   (k' = K - J; Om = 0.4355)"""
import sys, numpy as np
from scipy.special import kv
from scipy.integrate import quad
nu = 2/65; Om = 0.4355; J = 16
def consts(k):
    lam = 1j*k*Om; q = np.sqrt(lam/nu); c = 1/(2*np.pi*nu*q**2); aq = abs(q)
    def gF(r):
        x = q*r; K0, K1 = kv(0, x), kv(1, x)
        if abs(x) > 600: K0 = K1 = 0.0
        Ap = c*(-q**3*K1 + 2/r**3 - q**2*K0/r - 2*q*K1/r**2)
        Bp = c*(-4/r**3 + 2*q**2*K0/r + 4*q*K1/r**2 + q**3*K1)
        B = c*(2/r**2 - 2*q*K1/r - q**2*K0)
        return np.sqrt(abs(Ap + Bp)**2 + abs(Ap)**2 + 2*abs(B/r)**2)
    Wb = lambda r: np.sqrt((1 + r)*(1 + 2*r))
    f4 = lambda t: (Wb(np.exp(t))*gF(np.exp(t)))**(4/3)*2*np.pi*np.exp(2*t)       # r = e^t
    lo, hi = np.log(1e-8/aq), np.log(1e9)
    br = np.linspace(lo, hi, 60)
    I4 = sum(quad(f4, a, b, limit=200, epsabs=0, epsrel=1e-8)[0] for a, b in zip(br[:-1], br[1:]))
    # tail r > 1e9: |gradE| = |c| F0 / r^3, F0 = sqrt(|2-4|^2 + 2^2 + 2*2^2) = sqrt(16); Wb <= sqrt(2)(r+1) -> integrand ~ r^{-5/3}
    F0 = 4.0; tail = 2*np.pi*(np.sqrt(2)*1.000000001*abs(c)*F0)**(4/3)*1.5*(1e9)**(-1/3)
    C4 = (I4 + tail)**0.75
    g1 = lambda t: Wb(np.exp(t))*abs(q*kv(1, q*np.exp(t)))/(2*np.pi*nu)*2*np.pi*np.exp(2*t)
    b1 = np.linspace(np.log(1e-9/aq), np.log(700/aq), 40)
    q1 = sum(quad(g1, a, b, limit=200)[0] for a, b in zip(b1[:-1], b1[1:]))
    chk = (gF(1e-6/aq)*1e-6/aq, gF(1e6)*1e18/abs(c))   # -> r|gradE| ~ const at 0 ; r^3|gradE|/|c| -> 4 at inf
    return C4, q1, aq, abs(c), chk
if __name__ == '__main__':
    for a in sys.argv[1:]:
        K = float(a); k = K - J
        C4, q1, aq, cab, chk = consts(k)
        print(f"K={K:.4g} k'={k:.6g}: |q|={aq:.5g}  C4St={C4:.5g}  q1={q1:.4g}  C4Os={C4/(1-q1):.5g}  |c|={cab:.3g}  "
              f"chk r|dE|(0)={chk[0]:.4g} r^3|dE|/|c|(inf)={chk[1]:.4f}", flush=True)
