"""334: quotient the xv<->He4 near-degeneracy. Reconstruct the measured tau0 band profile (xv 29.9 + modes), refit with xv fixed
(even modes 4..12 free, L2(e^{eta^2/8}) on |eta|<=ETAC) and report modes + band residual change (rel to ||G||_w on the band)."""
import sys, math, numpy as np
from numpy.polynomial import hermite_e as He
def Gn(n, e):
    c = np.zeros(n+1); c[n] = 1; return (-1)**n*2**(-n/2)*He.hermeval(e/math.sqrt(2), c)*np.exp(-e**2/4)
R0 = 300.; ETAC = float(sys.argv[1]) if len(sys.argv) > 1 else 5.0
m0 = {4: .4949, 6: .6395, 8: .2206, 10: .02878, 12: .00126}; xv0 = 29.9
e = np.linspace(-ETAC, ETAC, 4001); w = np.exp(e**2/8); de = e[1]-e[0]
h = lambda xv: (1+xv/R0)**-.5*np.exp(-e**2/(4*(1+xv/R0)))
P = h(xv0) - Gn(0, e) + sum(a*Gn(n, e) for n, a in m0.items())
nG = math.sqrt(np.sum(Gn(0, e)**2*w)*de)
for xv in [float(x) for x in sys.argv[2].split(',')]:
    Bm = np.array([Gn(n, e) for n in m0]).T; y = P - (h(xv) - Gn(0, e)); W = np.sqrt(w)
    a, *_ = np.linalg.lstsq(Bm*W[:, None], y*W, rcond=None); res = math.sqrt(np.sum((y - Bm@a)**2*w)*de)/nG
    print('xv %6.1f modes %s band_res_w %.4f' % (xv, ','.join('%d:%.5f' % (n, v) for n, v in zip(m0, a)), res))
