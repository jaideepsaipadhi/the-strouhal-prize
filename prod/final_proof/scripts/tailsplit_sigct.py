"""97: sigma_ct(k) (91 sec 3.4, A-pairing modelled by a = ||Delta u||^2) for tails B / perp / Stokes-orthogonal T_k,
and sin2(J,T_k), S2, S0 for T_k.  Omega = 0.438 (St 0.1394), nu = 2/65.  Float, IND.
Usage: python3 tailsplit_sigct.py LAYOUT m1,m2,..  k1,k2,.."""
import sys, time, numpy as np
from tailsplit_core import *
import tailsplit_layout_defs as LD
Om, nu = 0.438, 2/65
name = sys.argv[1]; ms = [int(x) for x in sys.argv[2].split(",")]; ks = [int(x) for x in sys.argv[3].split(",")]
E, P, M = LD.lay(name); w2, w0 = weights(E)
print("## %s  Omega=%.3f nu=%.5f" % (name, Om, nu), flush=True)
for m in ms:
    t0 = time.time(); md = Mode(E, P, M, m, 16)
    NB = md.tail_basis("B"); NP = md.tail_basis("perp"); NPP = md.tail_basis("perpP")
    print("m=%3d perpP (Leray a_P-orth): lam_min(a_P/a)=%.3f  sin2_a(J,T)=%.4f S2=%.3f S0=%.3f | perp S2=%.3f S0=%.3f" % (
        m, md.lamP, md.sin2(NPP), md.sup(NPP, w2), md.sup(NPP, w0, "b0"), md.sup(NP, w2), md.sup(NP, w0, "b0")), flush=True)
    for k in ks:
        sB = md.sigma_ct(NB, k, Om, nu); sP = md.sigma_ct(NP, k, Om, nu)
        NS = md.tail_basis(("stokes", k, Om, nu)); sS = md.sigma_ct(NS, k, Om, nu)
        s2 = md.sin2(NS); S2 = md.sup(NS, w2); S0 = md.sup(NS, w0, "b0")
        print("m=%3d k=%3d sigma_ct: B=%.3e perp=%.3e stokes=%.1e | T_k: sin2=%.3f S2=%.3f S0=%.3f" % (m, k, sB, sP, sS, s2, S2, S0), flush=True)
    print("   (%.0fs)" % (time.time()-t0), flush=True)
