"""97: the T_perp leakage at a target drop (wall zone 175.3 -> 36.01 at r = 1.5).
L71r with M on [1.5,2.5] raised from 91 (ring rule) to M2; mode m = M2+1 .. 263 sampled; tail perp (max and min node rule).
Reports S2, S0 and the per-element Lambda_e/target_e on the wall element.  Float, IND.
Usage: python3 tailsplit_leak.py LAYOUT IDX M2,M2,..   (raise M of element IDX; the high-target side is IDX-1)"""
import sys, time, numpy as np
from tailsplit_core import *
import tailsplit_layout_defs as LD
lay = sys.argv[1]; iw = int(sys.argv[2])
E, P, M0 = LD.lay(lay); w2, w0 = weights(E); T = np.sqrt(w2); T4 = w0**0.25
for M2 in [int(x) for x in sys.argv[3].split(",")]:
    M = list(M0); M[iw] = max(M[iw], M2)
    Mwall = M[iw-1]
    print("## %s: M on [%g,%g] = %d (wall M=%d); n = %.3e" % (lay, E[iw], E[iw+1], M[iw], Mwall, ndof(P, M)), flush=True)
    for m in sorted(set([M[iw]+1, M[iw]+10, (M[iw]+Mwall)//2, Mwall])):
        if m > Mwall: continue
        for rule in (["max", "min"] if m == M[iw]+1 else ["max"]):
            t0 = time.time(); md = Mode(E, P, M, m, 16, rule); NT = md.tail_basis("perp")
            bl = md._elem(NT, "b2"); S2 = md.sup(NT, w2, blocks=bl)
            b0 = md._elem(NT, "b0"); S0 = md.sup(NT, w0, blocks=b0)
            r2 = (1/np.sqrt(md.sup_local(NT, blocks=bl)))/T; r0 = (1/md.sup_local(NT, blocks=b0)**0.25)/T4
            print("  m=%3d rule=%s S2=%.3f S0=%.3f  high-side min Lam2/t=%.3f Lam0/t=%.3f | global min Lam2/t=%.3f Lam0/t=%.3f (%.0fs)" % (
                m, rule, S2, S0, r2[iw-1], r0[iw-1], r2.min(), r0.min(), time.time()-t0), flush=True)
