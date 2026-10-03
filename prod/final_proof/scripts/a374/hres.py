"""374 step 1: representation-agnostic STRONG vorticity residual of the time-periodic NS problem on a physical theta grid.
R_k(r,theta) = ik Om zeta_k + [U.grad Z]_k - nu Lap zeta_k   (U, Z total incl. base; same convention as def350.curlF0).
psi_d(r) -> list d=0..4 of arrays (2K+1, NT): r-derivatives of the PERTURBATION psi_k(r, theta) on the theta grid."""
import numpy as np
TWO_PI = 2*np.pi
def thgrid(NT): return TWO_PI*np.arange(NT)/NT
def _dth(f, p, NT):
    m = np.fft.fftfreq(NT, 1/NT); return np.fft.ifft((1j*m)**p*np.fft.fft(f, axis=-1), axis=-1)
def _k2t(F, K, Nt):      # harmonics (2K+1, ...) -> time grid (Nt, ...)
    t = TWO_PI*np.arange(Nt)/Nt; E = np.exp(1j*np.outer(t, np.arange(-K, K+1))); return np.tensordot(E, F, axes=(1, 0))
def _t2k(G, K, Nt):
    t = TWO_PI*np.arange(Nt)/Nt; E = np.exp(-1j*np.outer(np.arange(-K, K+1), t))/Nt; return np.tensordot(E, G, axes=(1, 0))
def base_psi_d(r, NT, gb):
    th = thgrid(NT); return [gb.psi_base_radial(np.array([r]), d)[0]*np.sin(th) for d in range(5)]
def residual(psi_d, r, K, Om, nu, NT, base=None):
    p = [np.array(q, complex) for q in psi_d]
    if base is not None:
        for d in range(5): p[d][K] = p[d][K] + base[d]
    D = lambda f, q: _dth(f, q, NT)
    p0, p1, p2, p3, p4 = p
    ur = D(p0, 1)/r; ut = -p1
    z = -(p2 + p1/r + D(p0, 2)/r**2)
    z1 = -(p3 + p2/r - p1/r**2 + D(p1, 2)/r**2 - 2*D(p0, 2)/r**3)
    z2 = -(p4 + p3/r - 2*p2/r**2 + 2*p1/r**3 + D(p2, 2)/r**2 - 4*D(p1, 2)/r**3 + 6*D(p0, 2)/r**4)
    lap = z2 + z1/r + D(z, 2)/r**2
    Nt = 4*K + 4
    adv = _t2k(_k2t(ur, K, Nt)*_k2t(z1, K, Nt) + _k2t(ut/r, K, Nt)*_k2t(D(z, 1), K, Nt), K, Nt)
    k = np.arange(-K, K+1)[:, None]
    zp = z.copy()
    if base is not None:   # base is steady: ik Om acts on perturbation only (base has k=0)
        pass
    return 1j*k*Om*z + adv - nu*lap
