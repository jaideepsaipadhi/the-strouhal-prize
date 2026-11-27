import os, sys, numpy as np
G = os.environ['GALDIR']; sys.path.insert(0, G); sys.path.insert(0, os.path.join(G, '..', 'a412'))
import gal_newton as gn, gal_core as gc, gal_bc as gb, gal_fourier as gf
from liftlib import Lift
S = '6,10,128,10,G8:2:24:3:48:4,Z8.0:96'; R0 = float(sys.argv[1]); out = sys.argv[2]
x, meta = gn.load_checkpoint('/tmp/Ls5/orbit.npz'); C = gc._core_for(S); K, M = C.K, C.M
c, Om = gc.unpack_x(x, S)
T = gb.trace_coeffs(C.basis, c, R0)                           # (2K+1, 2M+1, 4) gal perturbation at R0
L = Lift('/tmp/lift12p_fine_m128.npz').fields(np.array([R0]))[..., 0]   # (4, 2KW+1, 2ML+1)
KW, ML = (L.shape[1] - 1) // 2, (L.shape[2] - 1) // 2
for d in range(4):
    T[K - KW:K + KW + 1, M - ML:M + ML + 1, d] += L[d] if ML <= M else L[d][:, ML - M:ML + M + 1]
D = float(np.real(gb.drag_functional(C.basis, c, 0.04)[0][K]))
cl = gb.closure_for(M, R0, 50.0); T0 = gb._base_trace(R0, M)
gA = np.zeros((2 * K + 1, 2 * M + 1), complex); gB = np.zeros_like(gA)
for kk in range(-K, K + 1):
    Tk = T[K + kk].T.copy()
    if kk == 0: Tk = Tk + T0
    gA[K + kk], gB[K + kk] = cl.rows(kk, Om, Tk, D)
np.savez(out, gA=gA, gB=gB, K=K, M=M, Om=Om, D=D)
print('R0', R0, 'Om', Om, 'D', D, 'max gA', abs(gA).max(), 'max gB', abs(gB).max())
