import os, sys, numpy as np
os.environ['GAL_R'] = '100'; sys.path.insert(0, '../gal')
import gal_bc as gb
cl = gb.closure_for(48, 100.0, 50.0); M = 48; K = 10
I = np.load('/tmp/gaW.npy'); D = float(sys.argv[1]); out = sys.argv[2]
gA = np.zeros((2 * K + 1, 2 * M + 1), complex)
for k in range(I.shape[0]):
    v = I[k].copy()
    if k == 0: v = v - 100 * cl.ssrc * D
    gA[K + k] = v
    if k > 0: gA[K - k] = np.conj(v[::-1])
gA[:, M] = 0
np.savez(out, gA=gA, gB=np.zeros_like(gA), K=K, M=M, D=D)
print('saved', out, np.round(abs(gA).max(1)[K:K + 5], 5))
