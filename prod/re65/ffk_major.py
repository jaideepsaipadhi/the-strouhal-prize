"""Is the k=0 CZ majorant FINITE against the anisotropic weight h^{1/2}_{1/2}?

The transfer lemma reduces (C8-ff-K) to finiteness of

    Maj(x) = (1/2) G_0(x) + C_R * inf_{d>0} [ d * sup_{B_d(x)} |grad G_0|  +  int_{|u|>d} G_0(x-u)/|u|^2 du ]

with C_R the CZ kernel constant: |R_ij(u)| <= (1/2pi)(1 + 2)/|u|^2 -> take C_R = 3/(2pi) (crude, honest).
Everything here uses the EXPLICIT steady kernel G_0 = (1/2pi) e^{lam x1} K_0(lam r), so there is no
principal-value/FFT artefact of the kind that wrecked the earlier box probe.

If sup_x Maj(x) * h^{1/2}_{1/2}(x) < infinity then K1-K3 transfer to every temporal harmonic with an
extra factor sqrt(2), and (C8-ff-K) is closed.
"""
import numpy as np
from scipy.special import kve, k1e

C_R = 3.0/(2*np.pi)

def G0(x1, x2, lam):
    r = np.hypot(x1, x2)
    r = np.maximum(r, 1e-12)
    # e^{lam x1} K_0(lam r) = e^{lam(x1-r)} * kve(0, lam r)   -- no overflow, no underflow
    return (1.0/(2*np.pi))*np.exp(lam*(x1-r))*kve(0, lam*r)

def gradG0_abs(x1, x2, lam):
    r = np.hypot(x1, x2); r = np.maximum(r, 1e-12)
    K0e = kve(0, lam*r); K1e = k1e(lam*r)
    pref = (1.0/(2*np.pi))*np.exp(lam*(x1-r))
    d1 = pref*(lam*K0e - lam*K1e*(x1/r))
    d2 = pref*(        - lam*K1e*(x2/r))
    return np.hypot(d1, d2)

def far_integral(x, lam, d, Rbox, n=1400):
    """int_{|u|>d} G_0(x-u)/|u|^2 du, in polar coordinates centred at x's offset u."""
    # log-spaced radius from d to Rbox, uniform angle; integrand ~ G_0(x-u)/rho^2 * rho drho dphi
    rho = np.logspace(np.log10(d), np.log10(Rbox), n)
    phi = np.linspace(0, 2*np.pi, 361)[:-1]
    RHO, PHI = np.meshgrid(rho, phi, indexing='ij')
    U1 = RHO*np.cos(PHI); U2 = RHO*np.sin(PHI)
    F = G0(x[0]-U1, x[1]-U2, lam)/RHO          # /rho^2 * rho = /rho
    # trapezoid in log rho: int f drho = int f*rho dlogrho
    val = np.trapezoid(np.trapezoid(F*RHO, np.log(rho), axis=0), phi)
    return val

def maj(x, lam, Rbox, ds=None):
    if ds is None: ds = np.logspace(-3, 1.0, 22)
    best = np.inf
    for d in ds:
        # sup of |grad G_0| on the ball B_d(x): sample the boundary and interior coarsely
        th = np.linspace(0, 2*np.pi, 49)[:-1]
        rr = np.linspace(0, d, 7)[1:]
        P1 = np.concatenate([[x[0]]] + [x[0]+r*np.cos(th) for r in rr])
        P2 = np.concatenate([[x[1]]] + [x[1]+r*np.sin(th) for r in rr])
        g = gradG0_abs(P1, P2, lam).max()
        best = min(best, d*g + far_integral(x, lam, d, Rbox))
    return 0.5*G0(x[0], x[1], lam) + C_R*best

if __name__ == '__main__':
    lam = 12.5
    print('lam = %g.  Maj(x) * weight, along rays; checked for convergence in the far-field cutoff Rbox.' % lam)
    print('%8s %8s   %12s %12s %12s' % ('r','theta/pi','Rbox=50','Rbox=100','Rbox=200'))
    for th in (0.0, 0.05, 0.25, 0.5, 1.0):
        for r in (1.0, 4.0, 16.0, 64.0):
            x = (r*np.cos(np.pi*th), r*np.sin(np.pi*th))
            s = r - x[0]
            w = np.sqrt(1+lam*r)*np.sqrt(1+lam*s)
            vals = [maj(x, lam, Rb)*w for Rb in (50.0, 100.0, 200.0)]
            print('%8.1f %8.2f   %12.5f %12.5f %12.5f' % (r, th, *vals))
        print()
