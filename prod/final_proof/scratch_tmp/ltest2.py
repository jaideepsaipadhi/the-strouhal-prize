import os, sys, numpy as np
sys.path.insert(0, '.')
os.environ.update(GAL_R='100', GAL_BC_G='/tmp/sg4g.npz', GAL_RE='50', GAL_BC_M0='DTN')
import gal_core as gc, gal_fourier as gf
S = '6,10,128,10,G12:7,Z~40:48'; x = np.load('/home/claude/the-strouhal-prize/prod/final_proof/data/re50/coupled_sg4_orbit.npz')['x']
c, Om = gc.unpack_x(x, S); c = np.asarray(c); C = gc._core_for(S); K, M = C.K, C.M; MB = int(os.environ.get('MB', 48))
z = np.load('/tmp/lift20.npz')
P = np.stack([gf.resize(gf.resize(z['P'][d], K, MB), K, M) for d in range(4)])
B = [C.basis.eval(C.rq, d) for d in range(4)]
# least squares on psi, psi', psi'' jointly
A = np.vstack(B[:3]); Y = np.concatenate([P[d].reshape(-1, len(C.rq)).T for d in range(3)], 0)
cL = np.linalg.lstsq(A, Y, rcond=None)[0].T.reshape(2 * K + 1, 2 * M + 1, -1)
for d in range(4): print('d%d fit rel err %.2e' % (d, abs(np.einsum('kmj,qj->kmq', cL, B[d]) - P[d]).max() / abs(P[d]).max()))
np.savez('/tmp/liftM.npz', P=np.stack([gf.resize(z['P'][d], K, MB) for d in range(4)]), PT=np.stack([gf.resize(z['PT'][d], K, MB) for d in range(4)]), rq=z['rq'], ML=MB, K=K)
os.environ['GAL_WAKELIFT'] = '/tmp/liftM.npz'; gc._LIFT = None
R1 = C.residual(c, Om, bc_rows=False)
gc._LIFT = None; del os.environ['GAL_WAKELIFT']
R2 = C.residual(c + cL, Om, bc_rows=False)
act = C.zone.act
print('interior residual: with lift %.3e, as coefficients %.3e, diff %.3e' % (abs(R1[:, act]).max(), abs(R2[:, act]).max(), abs((R1 - R2)[:, act]).max()))
