"""k0q_fields.py -- 170 part B: exact 2D Oseen(e1) point Oseenlets, split E = a (potential) + w (wake).
(d1 - nu Lap)u + grad p = e_j delta,  lam = 1/(2nu),  chi~ = e^{lam x} K0(lam r),  psi = (1/2pi)(log r + chi~).
  E_d = (g_O - d1 psi, -d2 psi),  g_O = (lam/pi) chi~ ;   E_l = (-d2 psi, d1 psi).
  a_d = -(1/2pi) (x,y)/r^2 (source),  a_l = (1/2pi)(-y,x)/r^2 (vortex): curl-free and div-free for r>0.
  w_d = (lam/2pi)( chi~ + e^{lam x}(x/r)K1 , e^{lam x}(y/r)K1 ),  w_l = (lam/2pi)( e^{lam x}(y/r)K1 , chi~ - e^{lam x}(x/r)K1 ).
Normalisation: int w_d1 dy -> 1 (unit force); overall signs irrelevant for all norms of products used in 170."""
import numpy as np
from scipy.special import kve
nu = 2/65; lam = 1/(2*nu)
def parts(X, Y):
    r = np.hypot(X, Y); z = lam*r; ex = np.exp(-lam*(r - X))      # e^{lam x} K_n(lam r) = kve(n,z) e^{-lam(r-x)}
    c0 = kve(0, z)*ex; c1 = kve(1, z)*ex; k = lam/(2*np.pi); r2 = r*r
    ad = np.array([-X/(2*np.pi*r2), -Y/(2*np.pi*r2)]); al = np.array([-Y/(2*np.pi*r2), X/(2*np.pi*r2)])
    wd = np.array([k*(c0 + X/r*c1), k*(Y/r*c1)]);      wl = np.array([k*(Y/r*c1), k*(c0 - X/r*c1)])
    return ad, wd, al, wl
def G(X, Y, ij):
    """flux tensor after Bernoulli removal: sym(E_i (x) E_j) - sym(a_i (x) a_j); returns (G11, G12, G21, G22)."""
    ad, wd, al, wl = parts(X, Y)
    A = {'d': ad, 'l': al}; W = {'d': wd, 'l': wl}
    i, j = ij
    Ei, Ej, ai, aj = A[i] + W[i], A[j] + W[j], A[i], A[j]
    out = np.empty((2, 2) + np.shape(X))
    for p in range(2):
        for q in range(2):
            out[p, q] = 0.5*(Ei[p]*Ej[q] + Ej[p]*Ei[q] - ai[p]*aj[q] - aj[p]*ai[q])
    return out
if __name__ == '__main__':   # self-checks: unit wake mass, Oseen residual of w (finite differences), Bernoulli identity
    x = 400.0; y = np.linspace(-60, 60, 200001); ad, wd, al, wl = parts(x + 0*y, y)
    print('int w_d1 dy at x=400:', np.trapezoid(wd[0], y), '  int w_l2 dy:', np.trapezoid(wl[1], y))
    h = 1e-3; X0, Y0 = 37.3, 1.7
    def E(X, Y, j):
        ad, wd, al, wl = parts(np.array(X), np.array(Y)); return (ad + wd) if j == 'd' else (al + wl)
    for j in 'dl':
        div = (E(X0+h, Y0, j)[0] - E(X0-h, Y0, j)[0] + E(X0, Y0+h, j)[1] - E(X0, Y0-h, j)[1])/(2*h)
        om = lambda X, Y: (E(X+h, Y, j)[1] - E(X-h, Y, j)[1] - E(X, Y+h, j)[0] + E(X, Y-h, j)[0])/(2*h)
        # vorticity obeys (d1 - nu Lap) om = 0 away from 0
        lap = (om(X0+h, Y0) + om(X0-h, Y0) + om(X0, Y0+h) + om(X0, Y0-h) - 4*om(X0, Y0))/h**2
        res = (om(X0+h, Y0) - om(X0-h, Y0))/(2*h) - nu*lap
        print(j, 'div =', f'{div:.2e}', ' vort-eq residual =', f'{res:.2e}', ' |om| =', f'{abs(om(X0,Y0)):.2e}')
