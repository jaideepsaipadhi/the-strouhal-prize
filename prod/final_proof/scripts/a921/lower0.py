"""921, section 6: the lower bound of 919 for harmonic 0 of the residual of the flow, on several meshes and with several numbers of points.  Only the functional F is used (the solutions are replaced by zero).
 If the value depends on the mesh and falls when the mesh and the rules get finer, it is the error of the program and not a lower bound.
 usage: [NODES=8,12 ANG=1 AMIN=.0025] lower0.py r_max step h0"""
import sys, os, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE + '/../a919')
import numpy as np
import dual2, flow2


class Zero:
    d = np.zeros(35)

    def values(s, r, theta):
        return np.zeros((35, 23, len(r), len(theta)))


rmax, step, h0 = [float(v) for v in sys.argv[1:4]]
F = flow2.orbit()
ends = [p.top for p in F.parts]
E = {k: e for k, e in dual2.ENDS.items()}
kmax = lambda r: max([k for k, e in E.items() if k and e > r], default=0)
wave = lambda r: step * 17 / kmax(r) if kmax(r) else 1e99
rk = dual2.radial_mesh(rmax, wave, lambda r: h0 * min(1, .5 + .25 * (r - 1)) if r < 3 else h0, ends, 1.)
tk = dual2.angular_mesh(float(os.environ.get('ANG', '1')), float(os.environ.get('AMIN', '.0025')))
t0 = time.time()
R = dual2.run([0], rk, tk, F, Zero(), None)
print('NODES=%s ANG=%s AMIN=%s : %d x %d cells, r < %g : harmonic 0: "|F| >= %.3e"   (%.0f s)' % (os.environ.get('NODES', '8,12'), os.environ.get('ANG', '1'), os.environ.get('AMIN', '.0025'), len(rk) - 1, len(tk) - 1, rmax, (2 * R[0][0, 0]) ** .5, time.time() - t0))
