import os, sys, numpy as np
os.environ['GAL_R'] = '100'; sys.path.insert(0, '../gal')
import gal_core as gc, gal_bc as gb
cl = gb.closure_for(48, 100.0, 50.0); M = 48
G = np.load('/tmp/g180at100.npz'); D = float(G['D'])
I = np.load('/tmp/gaW.npy')[0]; Mw = (len(I) - 1) // 2
for m in [1, 2, 3, 5]:
    mod = 100 * cl.ssrc[M + m] * D
    print('m %d  I_W %+.6fj  R ssrc D %+.6fj  gA0_W %+.6fj   orbit gA0 %+.6fj' % (m, I[Mw + m].imag, mod.imag, (I[Mw + m] - mod).imag, G['gA'][int(G['K']), int(G['M']) + m].imag))
