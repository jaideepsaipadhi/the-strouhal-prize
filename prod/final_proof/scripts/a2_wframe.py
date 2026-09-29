"""A2 option (a): Poincare constant of the MODULATED tail e^{ikS} T_B (radial model).
Lambda_w(kap) := inf_{t in T_B} ||d/dr (e^{i kap r} t)|| / ||t||  (r-weighted L2, one element).
Truncated tail (bubbles n0..n0+L) => computed value is an UPPER bound on the true inf,
i.e. the loss shown is a lower bound on the true loss (right direction for a negative claim).
Check at kap=0 against 61 (Lambda_{r,e}). Float, INDICATIVE."""
import numpy as np, scipy.linalg as sl
from a2_common import *

def lam(a, b, p, kap, L_=40):
    n0 = max(p-5, 0)
    B = bubble_vals(range(n0, n0+L_), (b-a)/2)
    R0 = np.array([l2_rows(c, a, b) for c in B])
    R1 = np.array([l2_rows(c, a, b, kap, der=1) for c in B])
    M0 = (R0.conj() @ R0.T); M1 = (R1.conj() @ R1.T)
    ev = sl.eigh(M1, M0, eigvals_only=True)
    return np.sqrt(max(ev[0], 0))

if __name__ == "__main__":
    print("# kap = k*g_S, g_S=%.4f ; Lambda_w vs Lambda0-kap" % G_S)
    for (a, b) in [(92, 100), (4, 12), (1, 1.5)]:
        for p in [16, 32, 64]:
            l0 = lam(a, b, p, 0.0)
            row = []
            for k in [1, 4, 8, 16, 25, 50]:
                kap = k*G_S; lw = lam(a, b, p, kap)
                row.append("k=%d: %.3f (L0-kap %.3f)" % (k, lw, l0-kap))
            print("[%g,%g] p=%d Lambda0=%.3f | " % (a, b, p, l0) + " | ".join(row))
    # far element [92,100]: p needed for Lambda_w >= 4, from Lambda_w ~ Lambda0 - kap and
    # 61's Lambda0 ~ p/(C_P h), C_P(p>=32)=0.99; spot-verified by one evaluation per k.
    print("# far element [92,100]: p_req = ceil(0.99*4*(4+k g_S)), verified Lambda_w(p_req)")
    import math
    for k in [0, 1, 4, 8, 16, 25]:
        p = max(16, math.ceil(0.99*4*(4+k*G_S)))
        print("k=%d p_req=%d Lambda_w=%.3f  (x%.1f radial dof vs k=0)" % (k, p, lam(92,100,p,k*G_S,L_=48), p/16.))
