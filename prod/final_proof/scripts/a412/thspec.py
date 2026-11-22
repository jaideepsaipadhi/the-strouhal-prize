"""theta-spectrum decay of the orbit coefficient fields (U_r, U_th, dr Om, dth Om / r) on r < 15, all harmonics k"""
import os, sys, numpy as np
sys.argv = sys.argv[:4]; sys.path.insert(0, '.'); import integ1 as I
for name, j in (('U', 0), ('U', 1), ('gradOm', 2), ('gradOm', 3)):
    A = np.zeros(len(I.ms))
    for k in I.H: A = np.maximum(A, abs(np.fft.fft(I.H[k][j], axis=1)[:, :len(I.ms)]).max(0) / I.NT)
    print(name, j, ' '.join('m%d:%.1e' % (m, A[m]) for m in (0, 8, 16, 24, 32, 42, 56, 64, 80, 96, 120)))
for j in (2, 3):
    B = np.zeros((len(I.r), len(I.ms)))
    for k in I.H: B = np.maximum(B, abs(np.fft.fft(I.H[k][j], axis=1)[:, :len(I.ms)]) / I.NT)
    hi = B[:, 100:].max(1); print('field', j, 'm>=100 content by r:', ' '.join('%.2f:%.0e' % (I.r[i], hi[i]) for i in range(0, len(I.r), 4)))
