"""Exact Oseenlet (drag) per unit drag D, U=e1, k=1/(2nu). Lamb form: u = grad phi + (1/2k) grad chi - chi e1,
chi = B e^{kx} K0(kr), phi = (B/2k) log r, B = k D / pi  (wake momentum deficit int chi dy = pi B/k = D).
psi = (B/2k) theta_(0,2pi) + (B/2) int_{-inf}^x e^{ks} K1(k rho) y/rho ds ;  omega = d_y chi = -B k e^{kx} K1(kr) y/r."""
import numpy as np
from scipy.special import kve
from scipy.integrate import quad
def fields(x, y, nu):
    k = 1/(2*nu); B = k/np.pi; r = np.hypot(x, y)
    om = -B*k*kve(1, k*r)*np.exp(k*(x - r))*y/r
    if y == 0.0 and x > 0: return B/(2*k)*np.pi, om
    f = lambda s: kve(1, k*np.hypot(s, y))*np.exp(k*(s - np.hypot(s, y)))*y/np.hypot(s, y)
    if x > 0:
        e = min(1.0, x); a = abs(y)
        I = quad(f, -np.inf, -e, limit=800, epsabs=1e-15)[0] + quad(f, -e, e, points=[0.0], limit=800, epsabs=1e-15, epsrel=1e-12)[0] \
            + quad(f, e, x, limit=800, epsabs=1e-15, epsrel=1e-12)[0]
    else:
        I = quad(f, -np.inf, x, limit=800, epsabs=1e-15, epsrel=1e-12)[0]
    th = np.arctan2(y, x) % (2*np.pi)
    return B/(2*k)*th + (B/2)*I, om
if __name__ == '__main__':
    nu = 2/46.367; R = 103.1
    # single-valuedness check: psi just above and below the wake axis
    for yy in (1e-3, -1e-3, 2.0, -2.0): print(yy, fields(R, yy, nu))
    for yy in (1e-3, -1e-3): print('upstream', yy, fields(-R, yy, nu))

def lift_fields(x, y, nu):
    """Exact lift Oseenlet (per unit circulation -1): psi = (1/2pi) log r - G, G = (1/2pi) e^{kx} K0(kr);
    omega = -Lap psi = 2k d_x G (away from the origin); (Lap - 2k d_x) G = -delta."""
    k = 1/(2*nu); r = np.hypot(x, y); e = np.exp(k*(x - r))
    G = kve(0, k*r)*e/(2*np.pi)
    dGx = (k*kve(0, k*r) - k*kve(1, k*r)*x/r)*e/(2*np.pi)
    return np.log(r)/(2*np.pi) - G, 2*k*dGx
