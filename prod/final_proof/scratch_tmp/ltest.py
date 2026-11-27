import os, sys, numpy as np, time
sys.path.insert(0, '.')
os.environ.update(GAL_R='100', GAL_BC_G='/tmp/sg4g.npz', GAL_RE='50', GAL_BC_M0='DTN')
import gal_core as gc
S = '6,10,128,10,G12:7,Z~40:48'; x = np.load('/home/claude/the-strouhal-prize/prod/final_proof/data/re50/coupled_sg4_orbit.npz')['x']
c, Om = gc.unpack_x(x, S); C = gc._core_for(S); t = time.time()
R = C.residual(np.asarray(c), Om); print('res max %.3e  (%.0fs)' % (abs(R).max(), time.time() - t))
