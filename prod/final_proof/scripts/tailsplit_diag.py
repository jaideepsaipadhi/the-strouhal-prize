"""97: per-element Lambda_e/target_e (level 2 and level 0) of T_perp for one (layout, M overrides, m).
Usage: python3 tailsplit_diag.py LAYOUT 'i:M,i:M' m1,m2 [rule]   Float, IND."""
import sys, numpy as np
from tailsplit_core import *
import tailsplit_layout_defs as LD
E, P, M = LD.lay(sys.argv[1]); M = list(M)
if sys.argv[2]:
    for s in sys.argv[2].split(","):
        i, v = s.split(":"); M[int(i)] = int(v)
rule = sys.argv[4] if len(sys.argv) > 4 else "max"
w2, w0 = weights(E); T = np.sqrt(w2); T4 = w0**0.25
print("## %s M=%s n=%.3e rule=%s" % (sys.argv[1], M, ndof(P, M), rule))
for m in [int(x) for x in sys.argv[3].split(",")]:
    md = Mode(E, P, M, m, 16, rule); NT = md.tail_basis("perp")
    b2 = md._elem(NT, "b2"); b0 = md._elem(NT, "b0")
    r2 = (1/np.sqrt(md.sup_local(NT, blocks=b2)))/T; r0 = (1/md.sup_local(NT, blocks=b0)**0.25)/T4
    print("m=%d S2=%.3f S0=%.3f" % (m, md.sup(NT, w2, blocks=b2), md.sup(NT, w0, blocks=b0)))
    for e in range(len(P)):
        print("   [%6.2f,%6.2f] M=%3d  Lam2/t=%.3f Lam0/t=%.3f%s" % (E[e], E[e+1], M[e], r2[e], r0[e], "  <-- J_m empty" if m > M[e] else ""))
    sys.stdout.flush()
