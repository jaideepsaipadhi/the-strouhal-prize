"""gal angular tail: at radius r, max over the top 8 |m| of |psi_{k,m}(r)| / max_m |psi_{k,m}(r)| and of omega via -lap."""
import os, sys, numpy as np
orb, size = sys.argv[1], sys.argv[2]; os.environ['GAL_R'] = '100'
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)) + '/../gal')
import gal_core as gc
c, Om = gc.unpack_x(np.load(orb)['x'], size); C = gc._core_for(size); b = C.basis; K = C.K; M = C.M; c = np.asarray(c)
z = C.zone; Min = z.M_in if z is not None else M; rd = z.r_d if z is not None else 0
for r in (5, 10, 20, 30, 38, 45, 60, 80, 99):
    Mr = Min if r < rd else M; B0, B1, B2 = (b.eval(np.array([float(r)]), d)[0] for d in (0, 1, 2))
    out = []
    for k in (0, 1, 2):
        m = np.arange(-M, M + 1); ps = c[K + k] @ B0; om = -(c[K + k] @ B2 + c[K + k] @ B1 / r - (m ** 2) * ps / r ** 2)
        sel = np.abs(m) <= Mr; a = np.abs(om[sel]); mm = np.abs(m[sel])
        out.append('k%d %.1e' % (k, a[mm > Mr - 8].max() / (float(os.environ['NORM']) if os.environ.get('NORM') else a.max())))
    print('r=%3d M=%3d  ' % (r, Mr) + '  '.join(out))
