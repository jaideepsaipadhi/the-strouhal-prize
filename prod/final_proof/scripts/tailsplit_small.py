"""97 small model: two elements [12,20,28], p=32; M-jump (100,300) vs no jump (300,300).
Tails B / perp / hyb: sin2, S2, S0 (weights = zone target 17.64), per-element effective Lambda.
Reproduces 80's qf_jump B-collapse as a sanity check.  Float, IND."""
import time, numpy as np
from tailsplit_core import *
E = [12, 20, 28]; P = [32, 32]; w2, w0 = weights(E)
for Mv in [(300, 300), (100, 300), (300, 100)]:
    for m in [50, 101, 120, 200, 300]:
        t0 = time.time()
        for Lt in [16, 24]:
            md = Mode(E, P, list(Mv), m, Lt)
            out = []
            for kind in ["B", "perp", "hyb"]:
                NT = md.tail_basis(kind)
                s2 = md.sin2(NT); S2 = md.sup(NT, w2); S0 = md.sup(NT, w0, "b0")
                Le = 1/np.sqrt(md.sup_local(NT))
                out.append("%s: sin2=%.2e S2=%.3f S0=%.3f Lam_e=%s" % (kind, s2, S2, S0, np.array2string(Le, precision=1)))
            print("M=%s m=%3d Lt=%d | %s" % (Mv, m, Lt, " | ".join(out)), flush=True)
        print("   (%.1fs)" % (time.time()-t0))
