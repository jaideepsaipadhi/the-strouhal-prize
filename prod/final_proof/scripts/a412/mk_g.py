"""419: g = outer-row defect of the uniform-Oseen closure at r0, evaluated on a larger-domain orbit's traces."""
import os, sys, numpy as np
R0 = float(os.environ.get('R0', 100)); os.environ['GAL_R'] = os.environ.get('GAL_R', '180')
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'gal'))
import gal_core as gc, gal_bc as gb
gc.set_re(50.0)
d = np.load(sys.argv[1], allow_pickle=True); size = sys.argv[2]
c, Om = gc.unpack_x(d['x'], size); core = gc._core_for(size); b, K, M = core.basis, core.K, core.M
Re = 50.0; cl = gb.closure_for(M, R0, Re)
T = gb.trace_coeffs(b, c, R0); D = float(np.real(gb.drag_functional(b, c, 2.0 / Re)[0][K]))
T0 = gb._base_trace(R0, M)
gA = np.zeros((2 * K + 1, 2 * M + 1), complex); gB = np.zeros_like(gA)
for kk in range(-K, K + 1):
    Tk = T[K + kk].T.copy()
    if kk == 0: Tk = Tk + T0
    A, Bw = cl.rows(kk, Om, Tk, D); gA[K + kk] = A; gB[K + kk] = Bw
np.savez(sys.argv[3], gA=gA, gB=gB, K=K, M=M, Om=Om, D=D)
print('Om %.8f D %.6f  |gA| per k:' % (Om, D), np.round(abs(gA).max(1)[K:], 6), ' |gB|:', np.round(abs(gB).max(1)[K:], 6))
