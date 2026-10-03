"""strong residual (hres, all k) of the reduced orbit at radii in inner / outer elements, relative to max|zeta_k| there."""
import os, sys, numpy as np
os.environ.setdefault('GAL_R','100'); os.environ.setdefault('GAL_BC_M0','DTN')
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [HERE, os.path.join(os.path.dirname(HERE), 'a374')]
from galred import *
import gal_newton as gn, gal_bc as gb, hres
gn.set_re(65); S = '8,6,320,2'
R = Reduced(S, r_d=30.0, M_in=24, n=12, log=lambda *a: None)
y = np.load('/tmp/claude-0/red_orbit_y.npy'); c, Om = gc.unpack_x(R.full(y), S); C = R.C; b = C.basis; K, M = C.K, C.M
NT = 4*M + 8; th = 2*np.pi*np.arange(NT)/NT; E = np.exp(1j*np.outer(th, np.arange(-M, M+1)))
print("element boundaries", [round(e[1], 1) for e in b.elems])
for r in (8.0, 14.0, 24.0, 36.0, 45.0, 62.0, 80.0, 95.0):
    rr = np.array([r]); ps = [np.tensordot(c, b.eval(rr, d), axes=([2], [1]))[:, :, 0] @ E.T for d in range(5)]
    Rr = hres.residual(ps, r, K, Om, C.nu, NT, base=hres.base_psi_d(r, NT, gb))
    mfr = np.fft.fftfreq(NT, 1/NT); d2 = lambda f: np.fft.ifft(-mfr**2*np.fft.fft(f))
    z = [-(ps[2][K+k] + ps[1][K+k]/r + d2(ps[0][K+k])/r**2) for k in range(K+1)]
    zone = 'inner (Fourier M_in=24)' if r < 30 else 'outer (hybrid n=12)'
    print(f"r={r:5.1f} {zone:24s} rel strong residual k=0,1,2: " + " ".join(f"{np.abs(Rr[K+k]).max()/np.abs(z[k]).max():.1e}" for k in range(K+1)))
