"""493: re-sample the 442 lift at another gal size's quadrature radii from the fine knot table (septic, C^3, exact knot
derivatives).  usage: lift_resample.py OLD_LIFT.npz FINE.npz SIZE OUT.npz"""
import os, sys, numpy as np
old, fine, size, out = sys.argv[1:5]; os.environ['GAL_R'] = '100'; os.environ['LIFT_SEPTIC'] = '0'
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here + '/../gal'); sys.path.insert(0, here)
import gal_core as gc, liftlib as ll
z = dict(np.load(old)); C = gc._core_for(size); rq = np.asarray(C.rq, float); L = ll.Lift(fine)
P = np.concatenate([L.fields(rq[i:i + 400]) for i in range(0, len(rq), 400)], axis=-1)
# check against the old file at its own radii
chk = L.fields(z['rq'][:2000]); print('septic vs stored P at old rq (first 2000): max abs %.2e (max |P| %.2e)' % (abs(chk - z['P'][..., :2000]).max(), abs(z['P']).max()))
z.update(P=P, rq=rq); np.savez(out, **z); print('wrote', out, P.shape)
