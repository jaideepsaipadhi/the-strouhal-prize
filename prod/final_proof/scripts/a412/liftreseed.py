"""keep the total field when the lift changes: c' = c + fit(L_old - L_new). usage: ORB SIZE LIFT_OLD LIFT_NEW OUT"""
import os, sys, numpy as np
orb, size, lo, ln, out = sys.argv[1:6]; os.environ['GAL_R'] = '100'
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)) + '/../gal')
import gal_core as gc, gal_fourier as gf
z0 = np.load(orb); c, Om = gc.unpack_x(z0['x'], size); c = np.asarray(c); C = gc._core_for(size); K, M = C.K, C.M
Lo, Ln = np.load(lo), np.load(ln)
P = np.stack([gf.resize(Lo['P'][d] - Ln['P'][d], K, M) for d in range(3)])
B = [C.basis.eval(C.rq, d) for d in range(3)]; A = np.vstack(B)
Y = np.concatenate([P[d].reshape(-1, len(C.rq)).T for d in range(3)], 0)
cL = np.linalg.lstsq(A, Y, rcond=None)[0].T.reshape(2 * K + 1, 2 * M + 1, -1)
if C.zone is not None: cL[:, ~C.zone.act] = 0
np.savez(out, x=gc.pack_x(c + cL, Om, size), **{k: z0[k] for k in z0.files if k != 'x'}); print('reseed |dL fit| %.3e' % abs(cL).max())
