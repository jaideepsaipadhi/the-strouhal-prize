"""Item 1 feasibility: psi - U y == BS(omega) + small potential, at points outside the wake (R180 orbit, k = 0 and k = 1)."""
import os, numpy as np
g = {'__file__': os.path.abspath('w_s1.py')}; exec(open('w_s1.py').read().split('F = sample_chunked')[0], g)
core, c, K, M = g['core'], g['c'], g['K'], g['M']
NR, NT = int(os.environ.get('NR', 500)), int(os.environ.get('NT', 1024))
xg, wg = np.polynomial.legendre.leggauss(NR)
Rmax = float(os.environ.get('RMAX', 175))
# graded radial: rho = 1 + (Rmax-1) * ((1+x)/2)^2
u = (1 + xg) / 2; rho = 1 + (Rmax - 1) * u ** 2; wr = wg / 2 * 2 * (Rmax - 1) * u
ps = [np.tensordot(c, core.basis.eval(rho, d), axes=([2], [1])) for d in range(4)]
_, _, z, _ = core._derive(ps, rho); _, _, bz, _ = core.base_fields(rho)
th = 2 * np.pi * np.arange(NT) / NT; E = np.exp(1j * np.outer(g['mv'], th))
for k in [0, 1]:
    Z = z[K + k] + (bz[K] if k == 0 else 0)
    om = np.einsum('mr,mt->rt', Z, E)                         # (NR, NT)
    X = rho[:, None] * np.cos(th); Y = rho[:, None] * np.sin(th); dA = (wr * rho)[:, None] * (2 * np.pi / NT)
    for (xt, yt) in [(100, 25), (100, -25), (60, 40), (0, 100), (130, 30)]:
        d2 = (X - xt) ** 2 + (Y - yt) ** 2
        bs = -np.sum(om * np.log(d2) / 2 * dA) / (2 * np.pi)
        o = g['sample'](np.array([float(xt)]), np.array([float(yt)]))
        psi = o[k][0][0] - (yt if k == 0 else 0)
        print('k %d (%4d,%4d): psi-Uy %+.6e%+.6ej  BS %+.6e%+.6ej  diff %.2e' % (k, xt, yt, psi.real, psi.imag, bs.real, bs.imag, abs(psi - bs)))
