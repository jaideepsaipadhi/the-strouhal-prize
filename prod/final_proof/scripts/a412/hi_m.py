"""Per-m 1D clamped problem with radial sup sbar(r)*c: smallest M such that lambda_min(m) >= delta for all |m| > M."""
import numpy as np, sys
from numpy.polynomial import legendre as Lg
from scipy.linalg import eigh
B_, J, nu, DELTA = 14., 60, 0.04, 0.05
S = np.load('/tmp/certrun/sgal_14_120_152.npy'); z120, _ = Lg.leggauss(120); sb120 = S.max(1)
zq, wq = Lg.leggauss(160); r = 1 + (B_ - 1) * (zq + 1) / 2; jac = (B_ - 1) / 2
sb = np.interp(zq, z120, sb120) * 1.02             # +2% guard for interpolation (to be replaced by interval sup)
P = np.array([Lg.legval(zq, np.eye(J)[j]) for j in range(J)]); dP = np.array([Lg.legval(zq, Lg.legder(np.eye(J)[j])) for j in range(J)])
d2P = np.array([Lg.legval(zq, Lg.legder(np.eye(J)[j], 2)) for j in range(J)])
w2 = (1 - zq**2)**2; dw2 = -4*zq*(1 - zq**2); d2w2 = -4 + 12*zq**2
phi = w2*P; phr = (dw2*P + w2*dP)/jac; phrr = (d2w2*P + 2*dw2*dP + w2*d2P)/jac**2; W = wq*jac*r
def lmin(m, c):
    L = phrr + phr/r - m*m*phi/r**2
    G = (phr*W)@phr.T + m*m*((phi/r**2)*W)@phi.T; Gs = (phr*W*sb*c)@phr.T + m*m*((phi/r**2)*W*sb*c)@phi.T
    return eigh(nu*(L*W)@L.T - Gs, G, eigvals_only=True)[0]
for c in [float(x) for x in sys.argv[1:]]:
    ls = [lmin(m, c) for m in range(0, 160)]
    bad = [m for m in range(160) if ls[m] < DELTA]
    print('c=%g: max |m| with lambda_min<delta = %s ; lambda_min at that+1 = %.3f' % (c, max(bad) if bad else -1, ls[max(bad)+1] if bad else ls[0]))
