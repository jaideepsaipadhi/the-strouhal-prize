# 526: pad an orbit and its closure g in m (M -> M2) with zeros
import os, sys, numpy as np
G = os.environ['GALDIR']; sys.path.insert(0, G)
import gal_newton as gn, gal_core as gc
src, S1, S2, out, gin, gout, R = sys.argv[1:8]
gc.RDOM = float(R); x, meta = gn.load_checkpoint(src); c1, Om = gc.unpack_x(x, S1)
K, M1, n = c1.shape[0] // 2, c1.shape[1] // 2, c1.shape[2]
M2 = gc.parse_size(S2, _env_default=False)['M']; c2 = np.zeros((2 * K + 1, 2 * M2 + 1, n), complex); c2[:, M2 - M1:M2 + M1 + 1] = c1
m2 = dict(meta); sz = gc.parse_size(S2, _env_default=False); sz['spec'] = S2; m2['size'] = sz; m2['size_spec'] = S2; m2['seed'] = src
gn.save_checkpoint(out, np.asarray(gc.pack_x(c2, Om, S2)), m2); print('orbit padded', M1, '->', M2, 'Om', Om)
z = dict(np.load(gin)); Mg = int(z['M'])
for key in ('gA', 'gB'):
    a = z[key]; b = np.zeros((a.shape[0], 2 * M2 + 1) + a.shape[2:], a.dtype); b[:, M2 - Mg:M2 + Mg + 1] = a; z[key] = b
z['M'] = np.array(M2); np.savez(gout, **z); print('g padded', Mg, '->', M2)
