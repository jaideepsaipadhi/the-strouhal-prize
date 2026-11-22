"""493: jumps of Omega and grad Omega at gal element nodes, per harmonic.  env ORB SIZE GAL_WAKELIFT_FINE"""
import os, numpy as np
g = {'__file__': os.path.join(os.path.dirname(os.path.abspath(__file__)), 'w_s1.py')}
src = open(g['__file__']).read(); exec(src.split('def cheb')[0], g); a = src.index('import sys as _s'); b = src.index('def sample_chunked'); exec(src[a:b], g)
th = np.linspace(0, 2 * np.pi, 64, endpoint=False)
nodes = sorted(set([e[0] for e in g['core'].basis.elems]))
for R in [x for x in nodes if 2 < x < 40]:
    o = [g['sample'](np.full(64, R + e) * np.cos(th), np.full(64, R + e) * np.sin(th)) for e in (-1e-7, 1e-7)]
    s = ' '.join('k%d:%.1e/%.1e' % (k, abs(np.c_[o[1][k][4], o[1][k][5]] - np.c_[o[0][k][4], o[0][k][5]]).max(), abs(np.c_[o[0][k][4], o[0][k][5]]).max()) for k in (0, 1, 2))
    print('r=%6.2f  [grad Om]/|grad Om|  %s' % (R, s))
