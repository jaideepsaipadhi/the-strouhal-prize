"""321: why Y_K plateaus. Interpolation error (n CGL nodes of the street312 map s = L(1+t)/(1-t) -> its 2n grid) of the two
far-field sectors of W*y_1: the Oseen-wave sector W*yE (smooth) and the memory wave W*e^{-i th s} h(s) (321 prediction).
Since Y_K = ||Ld^{-1} F_2n|| ~ max|interpolation error| (F_2n ~ J e, Ld^{-1}J = I - T), this is the Y_K floor of each sector."""
import os, sys, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import tail321 as T
L = 300.0; R0 = T.R0; k = 1; terms = [(T.aj(k)+0j, -T.gam(k)+0j, T.sig(k))]
sc = np.concatenate([np.arange(5, 3000, 10.0), np.geomspace(3000, 2e5, 200)])
hc = np.array([T.h_series(k, R0+v, terms, nh=2)[0] for v in sc])
hI = lambda s: np.interp(s, sc, hc.real)+1j*np.interp(s, sc, hc.imag)
W = lambda s: ((R0+s)/R0)**0.25
fT = lambda s: W(s)*np.exp(-1j*T.th(k)*s)*hI(np.maximum(s, 5.0))
fE = lambda s: W(s)*T.aj(k)*np.exp(-T.gam(k)*s)*((R0+s)/R0)**0.57
def cgl(n): return np.cos(np.pi*np.arange(n+1)/n)
def bary(tn, tp):
    w = np.where(np.arange(len(tn)) % 2, -1.0, 1.0); w[0] *= .5; w[-1] *= .5
    d = tp[:, None]-tn[None, :]; hit = np.abs(d) < 1e-14; d[hit] = 1.0; M = w[None, :]/d; M /= M.sum(1, keepdims=True)
    r, c_ = np.nonzero(hit); M[r] = 0.0; M[r, c_] = 1.0; return M
for n in [64, 96, 128, 320, 640]:
    t = cgl(n)[1:]; t2 = cgl(2*n)[1:]; s = L*(1+t)/(1-t); s2 = L*(1+t2)/(1-t2)
    tn = np.concatenate([[1.0], t]); M = bary(tn, t2)                  # value at t=1 is 0 (decay)
    for nm, f in (('E', fE), ('T', fT)):
        v = np.concatenate([[0], f(s)]); e = np.abs(M@v-f(s2)); i = np.argmax(e)
        print(f"n={n:4d} sector {nm}: max interp err {e.max():.3e} at s={s2[i]:.0f} (node spacing there {np.interp(s2[i], s[::-1], np.abs(np.gradient(s))[::-1]):.1f}, "
              f"carrier period {2*np.pi/abs(T.th(k)):.1f}); |f| there {abs(f(s2[i])):.2e}")
