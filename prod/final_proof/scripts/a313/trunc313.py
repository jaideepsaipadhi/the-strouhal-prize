"""313: orbit-side numbers for the k = 0 edge: |om_h,0| on r = R, the arb-table row-B defect bound R ||Xrad||_2 |om|,
and r_trunc,0 <= sum_m' c(m') |om_h,m'| (c from sym313's *_oob313.npz).  usage: GAL_R=.. python3 trunc313.py CKPT SIZE TABLE.npz OOB.npz"""
import sys, os, json
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "gal"))
import gal_newton as gn, gal_core as gc, gal_bc as gb
ck, S, tab, oob = sys.argv[1:5]
gn.set_re(float(os.environ.get("GAL_RE", "65")))
x, meta = gn.load_checkpoint(ck)
C = gc._core_for(S)
c, Om = gc.unpack_x(x, S)
b, K, M = C.basis, C.K, C.M
Rr = b.nodes[-1]
T = gb.trace_coeffs(b, c, Rr)[K].T + gb._base_trace(Rr, M)
om, omr = gb.omega_from_psi(T, Rr, M)
d = np.load(tab, allow_pickle=True); X, Xr = d["X"], d["Xrad"]
cm = np.load(oob)["c"]
rowB = Rr * (omr - X @ om)
print("ckpt %s (meta dtn_k0=%s bc_m0=%s): |om_0|_2 %.4e  |om_r,0|_2 %.4e  |row B (arb)| %.3e  |om_M|,|om_M-1| %.2e %.2e"
      % (ck, meta.get("dtn_k0"), meta.get("bc_m0"), np.linalg.norm(om), np.linalg.norm(omr), np.linalg.norm(rowB),
         abs(om[-1]), abs(om[-2])))
print("  table-defect bound  R ||Xrad||_2 |om| <= %.3e" % (Rr * np.linalg.norm(Xr, 2) * np.linalg.norm(om)))
print("  r_trunc,0 <= sum c(m')|om_m'| = %.3e   (relative to |om_r,0|: %.3e)" % (cm @ np.abs(om), (cm @ np.abs(om)) / np.linalg.norm(omr)))
