# 45 §3.3: k-uniformity of the Dirichlet slip coefficient for FIXED physical profiles (the only s-dependent
# piece not covered by the kernel-monotonicity lemma).  FLOAT, INDICATIVE.   ~2 min
import sys, math
import numpy as np
sys.argv = [sys.argv[0], "0.42", "2.0"]
import gpw_series as S
D = S.D; nu = S.nu
for G in [2.0, 11.22]:
    K = 287; sK = D.s_of(K)
    phi = np.exp(-S.SQ*S.TG); profs = []
    for m in range(3):
        profs.append(phi.copy()); phi = S.Mop(phi, sK, G, S.CH)/(nu*sK)
    for m, ph in enumerate(profs):
        yK = S.TG/sK
        fK = np.minimum(G*yK, S.CH)*ph           # physical flux profile f(y)
        out = []
        for k in [K, 2*K, 5*K, 20*K]:
            s = D.s_of(k)
            f = np.interp(S.TG/s, yK, fK, right=0.0)
            c, nb = S.dir_coef(s, f)
            out.append("k=%5d: %.4g (n*=%d)" % (k, c, nb))
        print("G=%.2f profile phi_%d  Dirichlet coef  " % (G, m) + " | ".join(out))
