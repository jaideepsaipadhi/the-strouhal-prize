"""435 item 1: gal vs W vorticity in the overlap x in [60, 100] (k = 0, 1, 2), relative to the field size."""
import os, sys, numpy as np
orb, size, wf = sys.argv[1], sys.argv[2], sys.argv[3]
os.environ.update(GAL_R='100', ORB=orb, SIZE=size)
g = {'__file__': os.path.abspath('w_s1.py')}; exec(open('w_s1.py').read().split('F = sample_chunked')[0], g)
src = open('couple.py').read(); a = src.index('def w_psi('); b = src.index('cl = gb.closure_for')
X0W = float(os.environ.get('X0W','60')); nu = 0.04; Wd2 = np.load(wf); exec(src[a:b], globals())
for x in [float(v) for v in os.environ.get("XS","65,75,85,95").split(",")]:
    eta = np.linspace(-4, 4, 41); y = eta * np.sqrt(nu * x); xs = np.full_like(y, x)
    o = g['sample'](xs, y)
    for k in (0, 1, 2):
        wg = o[k][1]; ww = w_psi(k, xs, y, 'om')
        print('x=%3.0f k=%d  max|om_gal - om_W| = %.3e   max|om_gal| = %.3e   rel %.2e' % (x, k, abs(wg - ww).max(), abs(wg).max(), abs(wg - ww).max() / abs(wg).max()))
        cfit = np.vdot(ww, wg) / np.vdot(ww, ww); print("      best scalar fit gal~c*W: |c| %.4f arg %.4f  residual rel %.2e" % (abs(cfit), np.angle(cfit), abs(wg - cfit*ww).max() / abs(wg).max()))
