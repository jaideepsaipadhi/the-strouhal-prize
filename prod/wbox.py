"""COUNT EIGENVALUES IN A RECTANGLE OF THE RIGHT HALF PLANE -- the crossing detector.

A disc centred on the Hopf frequency contains the eigenvalue whether it is stable or not, so it cannot
see the crossing. What detects the crossing is the count in the RIGHT HALF PLANE:

    box = { x0 < Re lam < x1 ,  y0 < Im lam < y1 },  x0 = 0.

N = 0 below Re_c and N = 1 above (the upper member of the conjugate pair). Both are INTEGERS, so a
coarse grid suffices -- which is the whole point of counting rather than converging sigma.
"""
import numpy as np, steadyom, hopfom
from winding import logdet


def build(a, psi, om):
    r, T = a.r, a.T; R = r[:, None]
    U1 = (steadyom.dth(psi, a)/R)*np.cos(T) - (-steadyom.dxi(psi, a.dxi)/R)*np.sin(T)
    U2 = (steadyom.dth(psi, a)/R)*np.sin(T) + (-steadyom.dxi(psi, a.dxi)/R)*np.cos(T)
    Om0r = steadyom.dxi(om, a.dxi)/R; Om0t = steadyom.dth(om, a)
    a.lam_e = 0.0; a.symbol()
    return a.assemble(U1, U2, Om0r, Om0t).tocsc(), hopfom.Bmat(a)


def box_path(x0, x1, y0, y1, nside):
    s = np.linspace(0, 1, nside, endpoint=False)
    b = [x0 + (x1-x0)*s + 1j*y0, x1 + 1j*(y0 + (y1-y0)*s),
         x1 - (x1-x0)*s + 1j*y1, x0 + 1j*(y1 - (y1-y0)*s)]
    return np.concatenate(b)


def count_box(J, B, x0, x1, y0, y1, nside=24, maxside=384):
    """Winding number of det(J - lam B) around the rectangle. Returns (N, max|darg|, nside, certified)."""
    while True:
        pts = box_path(x0, x1, y0, y1, nside)
        phs = np.array([logdet((J - p*B).tocsc())[1] for p in pts])
        d = np.diff(np.concatenate([phs, phs[:1]]))
        d = (d + np.pi) % (2*np.pi) - np.pi
        w = d.sum()/(2*np.pi); mx = np.abs(d).max()
        ok = (mx < np.pi/2) and (abs(w - round(w)) < 1e-6) and (round(w) >= 0)
        if ok or nside >= maxside:
            return (int(round(w)) if ok else w), mx, nside, ok
        nside *= 2
