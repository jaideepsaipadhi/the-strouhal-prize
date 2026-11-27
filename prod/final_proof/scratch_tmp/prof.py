import os, sys, cProfile, pstats, numpy as np
sys.path.insert(0, '.')
import gal_core as gc, gal_jac as gj, gal_newton as gn
size = os.environ['SZ']; d = np.load('/tmp/Lg6/orbit.npz', allow_pickle=True)
x = gn.prolong_gal(d['x'], '6,10,128,10,G12:7,Z~40:48', size)
v = np.random.default_rng(0).standard_normal(len(x)) * 1e-3
gj.jac_action(x, v, size)
cProfile.run('gj.jac_action(x, v, size)', '/tmp/jprof')
pstats.Stats('/tmp/jprof').sort_stats('cumulative').print_stats(25)
