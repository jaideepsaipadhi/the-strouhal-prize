import os, sys, numpy as np
def S(orb, size):
    os.environ.update(GAL_R='100', ORB=orb, SIZE=size); g = {'__file__': os.path.abspath('w_s1.py')}
    exec(open('w_s1.py').read().split('F = sample_chunked')[0], g); return g['sample']
A = S(sys.argv[1], sys.argv[2]); B = S(sys.argv[3], sys.argv[4]); nu = 0.04
for x in (2, 5, 10, 20, 40, 65, 95):
    y = np.linspace(-4, 4, 41) * np.sqrt(nu * x) if x > 5 else np.linspace(-2, 2, 41); xs = np.full_like(y, float(x))
    a = A(xs, y); b = B(xs, y)
    c = {k: np.vdot(a[k][1], b[k][1]) / np.vdot(a[k][1], a[k][1]) for k in (1, 2)}; print('     fit k1 |c|-1 %.1e arg %.1e  k2 |c|-1 %.1e arg %.1e' % (abs(c[1]) - 1, np.angle(c[1]), abs(c[2]) - 1, np.angle(c[2])))
    print('x=%3d ' % x + '  '.join('k%d %.1e' % (k, abs(a[k][1] - b[k][1]).max() / abs(a[k][1]).max()) for k in (0, 1, 2)))
