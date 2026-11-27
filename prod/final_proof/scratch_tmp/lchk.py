import os, sys, numpy as np
sys.path.insert(0, '.'); import liftlib
L = liftlib.Lift('/tmp/lift12t_fine.npz'); nu = 0.04
src = open('couple.py').read(); a = src.index('def w_psi('); b = src.index('cl = gb.closure_for')
g = dict(np=np, os=os, nu=nu, X0W=12.0, Wd2=np.load('/tmp/x12/w.npz')); exec(src[a:b], g); w_psi = g['w_psi']
for x in (30.0, 65.0):
    eta = np.linspace(-3, 3, 13); y = eta * np.sqrt(nu * x); r = np.hypot(x, y); th = np.arctan2(y, x)
    for k in (0, 1):
        pl = L.fields(r); mL = np.arange(-L.ML, L.ML + 1).astype(float); ri = 1 / r
        lz = -(pl[2] + pl[1] * ri - mL[None, :, None] ** 2 * pl[0] * ri ** 2)
        zl = np.array([np.sum(lz[L.KW + k][:, i] * np.exp(1j * mL * th[i])) for i in range(len(r))])
        zw = w_psi(k, np.full_like(y, x), y, 'om')
        print('x=%g k=%d  max|zL - zW| %.2e  max|zW| %.2e' % (x, k, abs(zl - zw).max(), abs(zw).max()))
