import os, sys, time, resource, numpy as np
sys.path.insert(0, '.')
import gal_core as gc, gal_pc
size = os.environ['SZ']; x = np.load(os.environ['ORBF'], allow_pickle=True)['x']
v = np.random.default_rng(1).standard_normal(len(x))
out = {}
for mode in ('0', '1'):
    os.environ['GAL_PC_BLOCKTRI'] = mode
    t = time.time(); pc = gal_pc.make_pc(x, size, memcap_gb=6); tb = time.time() - t
    t = time.time(); y = pc.apply(v); ta = time.time() - t
    out[mode] = y; print('BLOCKTRI=%s build %.1fs apply %.2fs  nnz %.3g' % (mode, tb, ta, pc.report['lu_nnz']), flush=True)
    del pc
print('rel diff of P^-1 v: %.2e' % (np.linalg.norm(out['0'] - out['1']) / np.linalg.norm(out['0'])))
