import os, sys, numpy as np
sys.path.insert(0, '.')
os.environ.update(GAL_R='100', GAL_BC_G='/tmp/sg4g.npz', GAL_RE='50', GAL_BC_M0='DTN', GAL_WAKELIFT='/tmp/lift12s.npz')
import gal_core as gc, gal_jac as gj
S = '6,10,128,10,G12:7,Z~40:48'; x = np.load('/tmp/gL/orbit2.npz')['x']
rng = np.random.default_rng(0); v = rng.standard_normal(len(x)) * 1e-3
Jv = gj.jac_action(x, v, S); h = 1e-4
fd = (gc.residual(x + h * v, S) - gc.residual(x - h * v, S)) / (2 * h)
print('|Jv| %.3e  |FD| %.3e  |Jv-FD| %.3e' % (np.linalg.norm(Jv), np.linalg.norm(fd), np.linalg.norm(Jv - fd)))
