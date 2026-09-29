# 39 §1: reproduce 30 §7.2 (d-half wall block, flux slot) and break it down by piece, y-range and argmax n.
# Same formulas as cert/wall_trace_A.py (imported). FLOAT, INDICATIVE.   Usage: python3 wallblock_repro.py [Omega]
import sys, math, os
import numpy as np
sys.argv = sys.argv[:2]
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'cert'))
import io, contextlib
with contextlib.redirect_stdout(io.StringIO()):
    import wall_trace_A as W
OM, nu, al, Bal, pref = W.OM, W.nu, W.al, W.Bal, W.pref
y, wy = W.y, W.wy
hfac = (1 + y)**al/(2 + y)
print("Omega = %.2f  pref = %.3f" % (OM, pref))
for k in [26, 100, 287]:
    s = W.s_of(k)
    n = np.arange(1, int(8*s) + 400)[:, None].astype(float)
    Rn = s + 2*n + 2
    wth = Rn/(nu*s*s)*n*W.Dm(n, s, y[None, :])
    wr = Rn/(nu*s*s)*(1 + y[None, :])*W.Dpm(n, s, y[None, :])
    wsum = (wth + wr)
    wthm = wth.max(axis=0); wrm = wr.max(axis=0)
    wmax = wthm + wrm   # 30's convention: sup_n w^theta + sup_n w^r
    nstar = n[wsum.argmax(axis=0), 0]
    tr = Bal*W.M1(math.sqrt(2)/s)
    Dtot = Bal*np.sum(wy*wmax*hfac)*nu*s
    print("\nk = %d, s = %.2f: trace %.2f, Dirichlet %.2f (units 1/(nu s), per (H+3.42S)); coef_H = %.0f, coef_S = %.0f" %
          (k, s, tr, Dtot, pref*(tr + Dtot), pref*(3.42*(tr + Dtot) + (s + 2)/s)))
    edges = [0, 1/s, 1.0, 10.0, 101.0]
    for a, b in zip(edges[:-1], edges[1:]):
        m = (y >= a) & (y < b)
        part = Bal*np.sum((wy*wmax*hfac)[m])*nu*s
        pth = Bal*np.sum((wy*wthm*hfac)[m])*nu*s; pr = Bal*np.sum((wy*wrm*hfac)[m])*nu*s
        ns = nstar[m]
        print("   y in [%7.4f,%6.1f): D = %6.2f (theta-part %6.2f, r-part %6.2f)  argmax n: min %d, median %d, max %d; d-half coef_H share %.0f" %
              (a, b, part, pth, pr, ns.min(), np.median(ns), ns.max(), pref*part))
    # share of n = 1 in the far part
    m = y >= 1.0
    w1 = wsum[0]  # n=1 only
    print("   far part (y>=1) with n=1 weight only: %.2f ; with sup_{n>=2}: %.2f" %
          (Bal*np.sum((wy*w1*hfac)[m])*nu*s, Bal*np.sum((wy*(wth[1:].max(axis=0)+wr[1:].max(axis=0))*hfac)[m])*nu*s))
