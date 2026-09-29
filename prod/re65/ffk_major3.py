"""Sharpened CZ majorant for (C8-ff-K).

Two corrections to ffk_major2:

 (a) C_R = 1/(2pi), not 3/(2pi).  With u = r(cos phi, sin phi),
         R_11 = (1/2pi)(1 - 2cos^2 phi)/r^2 = -cos(2 phi)/(2 pi r^2),
         R_12 = -(1/2pi) 2 cos phi sin phi / r^2 = -sin(2 phi)/(2 pi r^2),
         R_22 = +cos(2 phi)/(2 pi r^2),
     so EVERY component obeys |R_ij| <= 1/(2 pi r^2).  Free factor of 3.

 (b) the near term must use a genuine majorant for |grad G_z|, not "sqrt(2)|grad G_0|".
     |grad G_0| enjoys cancellation between its K_0 and K_1 parts; the harmonic kernel's does not
     line up the same way. The honest majorant is the SUM form
         |grad G_z| <= Gam(x) := (1/2pi) e^{lam(x1-r)} lam [ kve(0,lam r) + sqrt(2) k1e(lam r) ],
     using |K_0(mu r)| <= K_0(lam r) and |mu K_1(mu r)| <= sqrt(2) lam K_1(lam r) from F1-F3.

So   |E^{(z)}_ij(x)| <= (1/2)G_0(x) + C_R inf_d [ d sup_{B_d(x)} Gam + int_{|u|>d} G_0(x-u)|u|^{-2} du ].
"""
import numpy as np
from scipy.special import kve, k1e
C_R = 1.0/(2*np.pi)

def G0(x1, x2, lam):
    r = np.maximum(np.hypot(x1, x2), 1e-12)
    return (1.0/(2*np.pi))*np.exp(lam*(x1-r))*kve(0, lam*r)

def Gam(x1, x2, lam):
    r = np.maximum(np.hypot(x1, x2), 1e-12)
    return (1.0/(2*np.pi))*np.exp(lam*(x1-r))*lam*(kve(0,lam*r) + np.sqrt(2)*k1e(lam*r))

def maj(x, lam, Rbox, nr=500, nphi=200, ds=None):
    if ds is None: ds = np.logspace(-3.5, 1.0, 22)
    rho = np.logspace(-4.5, np.log10(Rbox), nr)
    phi = np.linspace(0, 2*np.pi, nphi+1)[:-1]
    RHO, PHI = np.meshgrid(rho, phi, indexing='ij')
    I = G0(x[0]-RHO*np.cos(PHI), x[1]-RHO*np.sin(PHI), lam)      # integrand for dlog(rho) dphi
    ang = np.trapezoid(I, phi, axis=1)
    lr = np.log(rho)
    cum = np.concatenate([[0.0], np.cumsum(0.5*(ang[1:]+ang[:-1])*np.diff(lr))])
    tot = cum[-1]
    th = np.linspace(0, 2*np.pi, 49)[:-1]
    best = np.inf
    for d in ds:
        far = tot - np.interp(np.log(d), lr, cum)
        rr = np.linspace(0, d, 6)[1:]
        P1 = np.concatenate([[x[0]]] + [x[0]+r*np.cos(th) for r in rr])
        P2 = np.concatenate([[x[1]]] + [x[1]+r*np.sin(th) for r in rr])
        best = min(best, d*Gam(P1, P2, lam).max() + far)
    return 0.5*G0(x[0], x[1], lam) + C_R*best

if __name__ == '__main__':
    # (a) verify the CZ component bound numerically
    phi = np.linspace(0, 2*np.pi, 20001)
    c, s = np.cos(phi), np.sin(phi)
    print('C_R check: max|1-2cos^2| = %.6f, max|2 cos sin| = %.6f  (both must be <= 1)'
          % (np.abs(1-2*c*c).max(), np.abs(2*c*s).max()))
    lam = 12.5
    rs  = np.concatenate([np.linspace(0.5, 4.0, 10), np.geomspace(5.0, 60.0, 7)])
    ths = np.concatenate([np.linspace(0.0, 0.32, 12), np.linspace(0.40, 1.0, 5)])
    best = (-1, None)
    for th in ths:
        for r in rs:
            x = (r*np.cos(np.pi*th), r*np.sin(np.pi*th)); sv = r - x[0]
            w = np.sqrt(1+lam*r)*np.sqrt(1+lam*sv)
            v = maj(x, lam, 120.0)*w
            if v > best[0]: best = (v, (r, th))
    print()
    print('SHARPENED sup of weighted majorant = %.4f  at r=%.2f, th/pi=%.3f' % (best[0], *best[1]))
    print('  previous (C_R=3/2pi, loose gradient) was 0.7967')
    print('  closed-form k=0 truth: E11=0.1979 E12=0.0957 E22=0.1224  -> dominated? %s'
          % ('YES' if best[0] >= 0.1979 else 'NO'))
