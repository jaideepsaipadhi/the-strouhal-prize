"""batched hres.residual: psi_d[d] arrays (B, 2K+1, NT); returns (B, 2K+1, NT)."""
import numpy as np
TWO_PI = 2*np.pi
def residual_b(psi_d, r, K, Om, nu, NT, base=None):
    p = [np.array(q, complex) for q in psi_d]
    if base is not None:
        for d in range(5): p[d][:, K] = p[d][:, K] + base[d]
    m = np.fft.fftfreq(NT, 1/NT)
    D = lambda f, q: np.fft.ifft((1j*m)**q*np.fft.fft(f, axis=-1), axis=-1)
    p0, p1, p2, p3, p4 = p
    ur = D(p0, 1)/r; ut = -p1
    z = -(p2 + p1/r + D(p0, 2)/r**2)
    z1 = -(p3 + p2/r - p1/r**2 + D(p1, 2)/r**2 - 2*D(p0, 2)/r**3)
    z2 = -(p4 + p3/r - 2*p2/r**2 + 2*p1/r**3 + D(p2, 2)/r**2 - 4*D(p1, 2)/r**3 + 6*D(p0, 2)/r**4)
    lap = z2 + z1/r + D(z, 2)/r**2
    Nt = 4*K + 4; t = TWO_PI*np.arange(Nt)/Nt; kk = np.arange(-K, K+1)
    E = np.exp(1j*np.outer(t, kk)); Ei = np.exp(-1j*np.outer(kk, t))/Nt
    k2t = lambda F: np.tensordot(E, F, axes=([1], [1])).transpose(1, 0, 2); t2k = lambda G: np.tensordot(Ei, G, axes=([1], [1])).transpose(1, 0, 2)
    adv = t2k(k2t(ur)*k2t(z1) + k2t(ut/r)*k2t(D(z, 1)))
    return 1j*kk[None, :, None]*Om*z + adv - nu*lap
