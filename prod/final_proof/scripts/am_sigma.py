"""am_sigma.py (137): linear growth rate sigma_r of the steady Re=65 flow from the s1 DNS linear phase
(lift peaks, t in windows before saturation) and the Landau prediction lambda_2 ~ -2 sigma_r. IND."""
import numpy as np
L = np.load('/root/cyl/dnsval/ck_s1.npz')['lift']
t, fy = L[:, 0], np.abs(L[:, 2])
i = np.where((fy[1:-1] > fy[:-2]) & (fy[1:-1] >= fy[2:]))[0] + 1
P = np.c_[t[i], fy[i]]; P = P[P[:, 1] > 1e-4]
for a, b in [(40, 80), (60, 100), (80, 120), (100, 140), (120, 160)]:
    s = (P[:, 0] >= a) & (P[:, 0] <= b)
    p = np.polyfit(P[s, 0], np.log(P[s, 1]), 1); print('[%d,%d] sigma_r = %.4f  (A %.1e..%.1e)' % (a, b, p[0], P[s, 1].min(), P[s, 1].max()))
