"""97: tails B / perp / hyb on real layouts.  Per mode m: sin2(J,T), S2, S0 (zone-target weights),
and the binding element's effective Lambda_e/target_e.  Float, IND.
Usage: python3 tailsplit_layout.py NAME [Lt]"""
import sys, time, numpy as np
from tailsplit_core import *
name = sys.argv[1]; Lt = int(sys.argv[2]) if len(sys.argv) > 2 else 16
from tailsplit_layout_defs import lay
E, P, M = lay(name)
w2, w0 = weights(E); T = np.sqrt(w2)
print("## %s Lt=%d  P=%s\n## M_e=%s\n## n = sum p_e(2M_e+1) = %.3e" % (name, Lt, P, M, ndof(P, M)), flush=True)
ms = sorted(set([0, 603] + [x for Me in M for x in (Me, Me+1)] ))
if len(sys.argv) > 3: ms = [int(x) for x in sys.argv[3].split(",")]
kinds = (["B", "perp"] if len(set(M)) == 1 else ["perp", "hyb"])
worst = {k: [9, 0, 0, None] for k in kinds}
for m in ms:
    if m > 603: continue
    t0 = time.time(); md = Mode(E, P, M, m, Lt); s = []
    for kind in kinds:
        NT = md.tail_basis(kind)
        s2 = md.sin2(NT); S0 = md.sup(NT, w0, "b0")
        bl = md._elem(NT, "b2"); S2 = md.sup(NT, w2, blocks=bl); rat = (1/np.sqrt(md.sup_local(NT, blocks=bl)))/T; e = int(np.argmin(rat))
        W = worst[kind]
        W[0] = min(W[0], s2); W[1] = max(W[1], S2); W[2] = max(W[2], S0)
        s.append("%s sin2=%.2e S2=%.3f S0=%.3f minLam/t=%.3f@[%g,%g]" % (kind, s2, S2, S0, rat[e], E[e], E[e+1]))
    print("m=%3d %s (%.0fs)" % (m, " | ".join(s), time.time()-t0), flush=True)
for k, W in worst.items():
    print("# %s: min sin2 %.3e  max S2 %.3f  max S0 %.3f" % (k, W[0], W[1], W[2]))
