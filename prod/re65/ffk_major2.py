"""Weighted CZ majorant, restructured: build ONE polar grid per evaluation point and obtain the far
integral for every trial d by masking it, instead of re-quadrating per d."""
import numpy as np
from scipy.special import kve, k1e
C_R = 3.0/(2*np.pi)

def G0(x1, x2, lam):
    r = np.maximum(np.hypot(x1, x2), 1e-12)
    return (1.0/(2*np.pi))*np.exp(lam*(x1-r))*kve(0, lam*r)

def gradG0_abs(x1, x2, lam):
    r = np.maximum(np.hypot(x1, x2), 1e-12)
    pref = (1.0/(2*np.pi))*np.exp(lam*(x1-r))
    d1 = pref*lam*(kve(0, lam*r) - k1e(lam*r)*(x1/r))
    d2 = -pref*lam*k1e(lam*r)*(x2/r)
    return np.hypot(d1, d2)

def maj(x, lam, Rbox, nr=700, nphi=240, ds=None):
    if ds is None: ds = np.logspace(-3, 1.0, 17)
    rho = np.logspace(-4, np.log10(Rbox), nr)
    phi = np.linspace(0, 2*np.pi, nphi+1)[:-1]
    RHO, PHI = np.meshgrid(rho, phi, indexing='ij')
    F = G0(x[0]-RHO*np.cos(PHI), x[1]-RHO*np.sin(PHI), lam)/RHO      # integrand in dlog(rho) dphi is F*RHO
    I = F*RHO
    # cumulative integral from Rbox inward, so far_int(d) = integral over rho in (d, Rbox)
    ang = np.trapezoid(I, phi, axis=1)                                # function of rho
    lr = np.log(rho)
    cum = np.concatenate([[0.0], np.cumsum(0.5*(ang[1:]+ang[:-1])*np.diff(lr))])
    tot = cum[-1]
    best = np.inf
    th = np.linspace(0, 2*np.pi, 33)[:-1]
    for d in ds:
        far = tot - np.interp(np.log(d), lr, cum)
        rr = np.linspace(0, d, 5)[1:]
        P1 = np.concatenate([[x[0]]] + [x[0]+r*np.cos(th) for r in rr])
        P2 = np.concatenate([[x[1]]] + [x[1]+r*np.sin(th) for r in rr])
        best = min(best, d*gradG0_abs(P1, P2, lam).max() + far)
    return 0.5*G0(x[0], x[1], lam) + C_R*best

if __name__ == '__main__':
    lam = 12.5
    print('lam = %g.  Maj(x)*h^{1/2}_{1/2}(x), convergence in the far cutoff Rbox.' % lam)
    print('%7s %8s  %11s %11s %11s' % ('r','th/pi','Rbox=50','Rbox=100','Rbox=200'))
    worst = 0.0
    for th in (0.0, 0.02, 0.1, 0.5, 1.0):
        for r in (0.5, 2.0, 8.0, 32.0):
            x = (r*np.cos(np.pi*th), r*np.sin(np.pi*th)); s = r - x[0]
            w = np.sqrt(1+lam*r)*np.sqrt(1+lam*s)
            v = [maj(x, lam, Rb)*w for Rb in (50.0, 100.0, 200.0)]
            worst = max(worst, v[-1])
            print('%7.1f %8.2f  %11.5f %11.5f %11.5f' % (r, th, *v))
        print()
    print('worst weighted majorant seen: %.5f' % worst)
