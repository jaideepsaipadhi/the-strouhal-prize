import os, sys, time, numpy as np
sys.path.insert(0, '.')
import gal_core as gc, gal_jac as gj, gal_pc, gal_newton as gn
size = os.environ['SZ']; d = np.load('/tmp/Lg6/orbit.npz', allow_pickle=True)
x = gn.prolong_gal(d['x'], '6,10,128,10,G12:7,Z~40:48', size)
v = np.random.default_rng(0).standard_normal(len(x)) * 1e-3
for i in range(2):
    t = time.time(); Jv = gj.jac_action(x, v, size); print('jac_action %.1fs' % (time.time() - t), flush=True)
pc = gal_pc.make_pc(x, size, memcap_gb=6)
for i in range(2):
    t = time.time(); y = pc.apply(v); print('pc.apply %.1fs' % (time.time() - t), flush=True)
