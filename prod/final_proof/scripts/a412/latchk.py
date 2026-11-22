"""473b: lateral Dirichlet data of W (psi_ext = BS(W) + H + y) vs gal's own psi at the lateral nodes inside r < 100."""
import os, sys, numpy as np
d = sys.argv[1]; os.environ.update(GAL_R='100', ORB='/tmp/Lg6/orbit.npz', SIZE='6,10,128,10,G12:7,Z~40:48')
g = {'__file__': os.path.abspath('w_s1.py')}; exec(open('w_s1.py').read().split('F = sample_chunked')[0], g)
G = np.load(d + '/wgrid.npz'); L = np.load(d + '/lat.npz'); xf, yv, lat = G['xf'], G['yv'], G['lat']
fin = np.isfinite(xf); idx = np.where(lat & fin & (np.hypot(np.where(fin, xf, 0), yv) < 99))[0]
o = g['sample'](xf[idx], yv[idx])
for k in (1, 2):
    a = L['ps%d' % k][idx]; b = o[k][0] if not os.environ.get('CONJ') else np.conj(o[k][0])
    print('k=%d lateral nodes in r<99: %d   max|psi_gal| %.3e   max|psi_ext - psi_gal| %.3e  (rel %.2e);  by x:' % (k, len(idx), abs(b).max(), abs(a - b).max(), abs(a - b).max() / abs(b).max()))
    for x0 in (62, 70, 80, 90, 98):
        j = np.argmin(abs(xf[idx] - x0)); print('    x=%.1f y=%.2f  gal %.3e  ext %.3e  diff %.2e' % (xf[idx][j], yv[idx][j], abs(b[j]), abs(a[j]), abs(a[j] - b[j])))
