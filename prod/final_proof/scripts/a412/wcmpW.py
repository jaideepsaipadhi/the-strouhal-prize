"""W vs W (two lateral extents) on the street centreline region, k = 0, 1."""
import os, sys, numpy as np
src = open('couple.py').read(); a = src.index('def w_psi('); b = src.index('cl = gb.closure_for'); nu = 0.04; X0W = 60.
def load(f):
    global Wd2; Wd2 = np.load(f); ns = {}; exec(src[a:b], {**globals(), 'Wd2': Wd2}, ns); return ns['w_psi'], Wd2
for x in (65., 85., 150., 300.):
    eta = np.linspace(-4, 4, 33); y = eta * np.sqrt(nu * x); xs = np.full_like(y, x); out = []
    for f in sys.argv[1:3]:
        Wd2 = np.load(f); g = dict(globals()); g['Wd2'] = Wd2; exec(src[a:b], g); out.append([g['w_psi'](k, xs, y, 'om') for k in (0, 1)])
    for k in (0, 1): print('x=%4.0f k=%d  max|W_a - W_b| %.2e   max|W_a| %.2e   rel %.2e' % (x, k, abs(out[0][k] - out[1][k]).max(), abs(out[0][k]).max(), abs(out[0][k] - out[1][k]).max() / abs(out[0][k]).max()))
