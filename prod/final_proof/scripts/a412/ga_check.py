import os, sys, numpy as np
os.environ['GAL_R'] = '180'; sys.path.insert(0, '../gal')
import gal_core as gc, gal_bc as gb, gal_fourier as gf
gc.set_re(50.0)
d = np.load('/home/claude/the-strouhal-prize/data/re50/orbit_Re50_R180_16_10_48_10.npz', allow_pickle=True)
c, Om = gc.unpack_x(d['x'], '16,10,48,10'); core = gc._core_for('16,10,48,10'); K, M = core.K, core.M
G = np.load('/tmp/g180at100.npz'); gA = G['gA']
R = 100.0
# Gauss-Legendre in rho over [100,180], vorticity coefficients per (k,m)
xg, wg = np.polynomial.legendre.leggauss(400)
rho = 140 + 40 * xg; w = 40 * wg
ps = [np.tensordot(c, core.basis.eval(rho, dd), axes=([2], [1])) for dd in range(4)]
ur, ut, z, z1 = core._derive(ps, rho)
mv = np.arange(-M, M + 1)
for k in [1, 2, 0]:
    I = np.array([np.sum(w * (R / rho) ** abs(m) * z[K + k, M + m] * rho) for m in mv])
    sel = [M + 1, M + 2, M + 3, M - 1, M + 5]
    print('k', k, ' m:', mv[sel])
    print('   gA   ', np.round(gA[K + k, sel], 6))
    print('   I    ', np.round(I[sel], 6))
