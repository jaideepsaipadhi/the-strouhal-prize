import os, sys, numpy as np
sys.path.insert(0, '.')
import gal_pc
size = os.environ['SZ']; x = np.load(os.environ['ORBF'], allow_pickle=True)['x']
v = np.random.default_rng(1).standard_normal(len(x)); out = {}
for mode, dense in (('0','0'), ('1','1')):
    os.environ['GAL_PC_BLOCKTRI'] = mode; os.environ['GAL_PC_DENSEBUILD'] = dense
    pc = gal_pc.make_pc(x, size, memcap_gb=6); out[mode] = pc.apply(v); del pc
print('rel diff dense-block vs SuperLU: %.2e' % (np.linalg.norm(out['0'] - out['1']) / np.linalg.norm(out['0'])))
