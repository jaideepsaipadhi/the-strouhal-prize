# 45_GP_WIENER §4: q + dq on a K grid and the thresholds.  FLOAT, INDICATIVE.
# Usage: python3 gpw_thresh.py [Omega] [K ...]   (~40 s matrix build + ~20 s per K; two halves in parallel fit in < 10 min)
#   dq_45(K,G) = min( expansion bound of gpw_expand.best_dq ,  40's eta=0 bound R_0 = M * Xi(f_0) )
import sys, math
import numpy as np
argv = sys.argv[1:]
OM = argv[0] if argv else '0.42'
Ks = [int(a) for a in argv[1:]] or [287, 400, 600, 900, 1300, 2000]
sys.argv = [sys.argv[0], OM]
import gpw_expand as E
for K in Ks:
    s = E.D40.s_of(K); y = E.T/s
    for G in [2.0, 5.0, 11.22, 20.0]:
        o = E.best_dq(K, G, tds=(5, 10, 20, 1e9))
        R0 = o['M']*np.max(E.Wy(y)*np.minimum(G*y, 1.3)*np.exp(-E.SQ*s*y))/math.sqrt(K)
        dq = min(o['dq'], R0); q = 4.36*G/(K*E.OM)
        print("ROW K=%d G=%.2f q30=%.4f dq45=%.4g (N=%d) q+dq=%.4g | 40 eta=0: %.4g" % (K, G, q, dq, o['N'] if o['dq'] <= R0 else 0, q + dq, R0), flush=True)
