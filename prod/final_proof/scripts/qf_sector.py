"""80 part (1), angular: margin dM needed if the phase transfer is only required on a wake sector
|theta| <= th0 (smooth window chi = 1 there, width th0/2 roll-off), i.e. the l1 Fourier tail of
chi(theta) e^{ikS(r cos theta)} beyond dM, vs the full ring (chi = 1). r = 100, 52, 28, 12. The off-sector
remainder costs ||f~ (1-chi)|| (must be certified separately). Float, INDICATIVE."""
import numpy as np
from scipy.special import erf
from qf_common import S_of_x1
nth = 16384; th = 2*np.pi*(np.arange(nth)/nth); th = np.where(th > np.pi, th-2*np.pi, th)
def dM_for(f, tg):
    a = np.abs(np.fft.fft(f))/nth; j = np.abs(np.fft.fftfreq(nth, 1/nth)).astype(int)
    order = np.argsort(j); cum = np.cumsum(a[order][::-1])[::-1]   # tail from index
    js = j[order]
    for i in range(len(js)):
        if cum[i] <= tg: return int(js[i]) - 1 if i else 0
    return None
print("# r  k | full ring dM@7.6e-3  | th0=0.3  | th0=0.15 | th0=0.08   (dM @ 7.6e-3 ; own window width at k=0)")
for r in [100, 52, 28, 12]:
    for k in [1, 8, 25, 50]:
        row = []
        for th0 in [None, 0.3, 0.15, 0.08]:
            chi = np.ones(nth) if th0 is None else (erf((th+th0)/(th0/4)) - erf((th-th0)/(th0/4)))/2
            f = chi*np.exp(1j*k*S_of_x1(r*np.cos(th)))
            row.append("%5s(%4s)" % (dM_for(f, 7.6e-3), dM_for(chi.astype(complex), 7.6e-3)))
        print("%3d %2d | " % (r, k) + " | ".join(row))
