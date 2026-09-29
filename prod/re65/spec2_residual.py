"""spec2_: INDEPENDENT spectral continuum residual (cross-check; written without reading spec_*.py).

Coordinates: xi = ln r in [0, L], s = 2 xi/L - 1 in [-1,1] (Chebyshev T_j(s));
             phi in [0,2pi) Fourier, theta = phi - a(xi) sin phi (wake sine map, a = 1 - delta(xi));
             t Fourier, e^{i k Om t}.
Field f(xi,phi,t) = sum_{k,j,m} C[k,j,m] e^{ikOm t} T_j(s) e^{i m phi},  k=-K..K (index k+K), m=-M..M (index m+M).
Real fields: C[-k,j,-m] = conj C[k,j,m] (not enforced; evaluation returns complex, real part meaningful).

Continuum (interior) residual, matching orbit.py / omann.py conventions (psi = TOTAL streamfunction,
u_r = psi_theta / r, u_theta = -psi_r, nu = 2/Re):
   F_psi = Dxi^2 psi + Dth^2 psi + e^{2 xi} om                        ( = r^2 (Lap psi + om) )
   F_om  = nu e^{-2xi}(Dxi^2 om + Dth^2 om) - e^{-2xi}(psi_th om_xi - psi_xi om_th) - d_t om
with mapped derivatives (Theta = 1 - a cos phi, c = a' sin phi / Theta):
   Dth = Theta^{-1} d_phi,  Dxi = d_xi + c d_phi   (d/dxi at fixed theta)
   Dth^2 f = f_pp/Theta^2 - a sin phi f_p/Theta^3
   Dxi^2 f = f_xx + 2c f_xp + c^2 f_pp + (c_x + c c_p) f_p
   c_x = a'' sin/Theta + a'^2 sin cos/Theta^2,  c_p = a' cos/Theta - a a' sin^2/Theta^2
Boundary rows (wall / DtN) are NOT included: this is the PDE (interior) residual only.
"""
import numpy as np
from numpy.polynomial import chebyshev as Ch


def a_default(xi):
    """a = 1 - delta, delta = 0.25 e^{-xi/2}; returns a, a', a''."""
    d = 0.25*np.exp(-xi/2)
    return 1 - d, 0.5*d, -0.25*d


def _cheb_mats(xi, L, Nx):
    s = 2*xi/L - 1
    I = np.eye(Nx)
    T0 = np.stack([Ch.chebval(s, I[j]) for j in range(Nx)], 1)
    T1 = np.stack([Ch.chebval(s, Ch.chebder(I[j])) for j in range(Nx)], 1)*(2/L)
    T2 = np.stack([Ch.chebval(s, Ch.chebder(I[j], 2)) for j in range(Nx)], 1)*(2/L)**2
    return T0, T1, T2


def evaluate(Cpsi, Com, Om, Re, L, xi, phi, t, afun=a_default):
    """Return F_psi, F_om on the tensor grid xi x phi x t (shape (len xi, len phi, len t))."""
    nk, Nx, nm = Cpsi.shape; K = (nk-1)//2; M = (nm-1)//2
    kk = np.arange(-K, K+1); mm = np.arange(-M, M+1)
    X0, X1, X2 = _cheb_mats(np.asarray(xi, float), L, Nx)
    E = np.exp(1j*np.outer(phi, mm))                 # (Np, nm)
    Tt = np.exp(1j*Om*np.outer(t, kk))                # (Nt, nk)

    def ev(C, X, p, dt=False):
        W = E*(1j*mm)**p
        Ck = C*(1j*kk*Om)[:, None, None] if dt else C
        return np.einsum('kjm,aj,bm,ck->abc', Ck, X, W, Tt, optimize=True)

    def derivs(C):
        return dict(f=ev(C, X0, 0), x=ev(C, X1, 0), p=ev(C, X0, 1), xx=ev(C, X2, 0),
                    xp=ev(C, X1, 1), pp=ev(C, X0, 2))
    P = derivs(Cpsi); W = derivs(Com); Wt = ev(Com, X0, 0, dt=True)
    a, a1, a2 = afun(np.asarray(xi, float))
    A = a[:, None, None]; A1 = a1[:, None, None]; A2 = a2[:, None, None]
    sn = np.sin(phi)[None, :, None]; cs = np.cos(phi)[None, :, None]
    Th = 1 - A*cs
    c = A1*sn/Th
    cx = A2*sn/Th + A1**2*sn*cs/Th**2
    cp = A1*cs/Th - A*A1*sn**2/Th**2

    def Dx(D): return D['x'] + c*D['p']
    def Dt(D): return D['p']/Th
    def lap(D):   # Dxi^2 + Dth^2  ( = r^2 Lap )
        return (D['xx'] + 2*c*D['xp'] + c**2*D['pp'] + (cx + c*cp)*D['p']
                + D['pp']/Th**2 - A*sn*D['p']/Th**3)
    X = np.asarray(xi, float)[:, None, None]
    e2 = np.exp(2*X); nu = 2.0/Re
    Fpsi = lap(P) + e2*W['f']
    Fom = (nu*lap(W) - (Dt(P)*Dx(W) - Dx(P)*Dt(W)))/e2 - Wt
    return Fpsi, Fom


def project(f, K, Nx, M, L, Om, nt=None, nphi=None, nx=None):
    """Coefficients of f(xi,phi,t) (vectorised callable) by Chebyshev-Gauss interpolation x FFT (for tests)."""
    nx = nx or Nx; nphi = nphi or 4*M+4; nt = nt or 4*K+4
    s = np.cos(np.pi*(np.arange(nx)+0.5)/nx); xi = L*(s+1)/2
    ph = 2*np.pi*np.arange(nphi)/nphi; t = 2*np.pi/Om*np.arange(nt)/nt
    V = f(xi[:, None, None], ph[None, :, None], t[None, None, :])
    V = np.fft.fft(np.fft.fft(V, axis=1)/nphi, axis=2)/nt
    C = np.zeros((2*K+1, Nx, 2*M+1), complex)
    Vc = np.stack([Ch.chebfit(s, V[:, :, :].reshape(nx, -1).real, Nx-1)
                   + 1j*Ch.chebfit(s, V.reshape(nx, -1).imag, Nx-1)], 0)[0].reshape(Nx, nphi, nt)
    for k in range(-K, K+1):
        for m in range(-M, M+1):
            C[k+K, :, m+M] = Vc[:, m % nphi, k % nt]
    return C
