"""Measure the ASYMPTOTIC harmonic decay ratio of the periodic orbit (the L3 / K-truncation input).
Reuses m1s.py's orbit block, then prints |omega_k|/|omega_0| for k = 0..31 and the successive ratios.
Usage: python3 spec_meas.py Nr Nt K R"""
import numpy as np, sys
src = open('/root/cyl/m1s.py').read()
src = src[:src.index('# ---- grid operators')]
exec(src)
a = np.array([float(np.linalg.norm(cw[j]) / np.linalg.norm(cw[0])) for j in range(32)])
print(f'\nGRID {Nr}x{Nt}  R={R}  T={T:.6f}  Omega={Om:.6f}')
print(' k   |w_k|/|w_0|      ratio')
for j in range(1, 32):
    print(f'{j:3d}  {a[j]:.6e}   {a[j]/a[j-1]:8.4f}')
m = a[3:12]
print('\ngeometric fit over k=3..11: ratio =', float(np.exp(np.polyfit(range(3,12), np.log(m), 1)[0])))
print('floor (min over k>=12):', a[12:].min(), ' at k =', int(np.argmin(a[12:])+12))
