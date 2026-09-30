"""rc_ring_layout.py -- 178: 112's ring constants (rc_ring.py machinery, whole-plane Oseen core proxy, Schur-test UPPER
bounds of the proxy operators) at the R2 = 100 production layout: rho0 = 20, S2 = [20, 24], rho_a = 28.9, rho_b = 34.7,
S1 = [37, 50], R2 = 100.  Per k: a = ||E_{c->e}|| (= y_b), b_loc, b_S1, cw terms.  FLOAT, IND (proxy core).
usage: python3 rc_ring_layout.py k1 k2 ..."""
import sys, json, time
sys.argv = [sys.argv[0]] + sys.argv[1:]
import numpy as np
exec(open('rc_ring.py').read().split("def main():")[0])
ks = [int(a) for a in sys.argv[1:]] or [0, 1, 2, 4, 8, 16, 32, 56]
radii_all = sorted(set(np.geomspace(20, 1e4, 40).round(3)))
Utab = ubar_table(radii_all); ra = np.array(radii_all)
def Ufun(r):
    j = min(np.searchsorted(ra, r), len(ra) - 1); jm = max(j - 1, 0)
    return tuple(max(Utab[ra[j]][i], Utab[ra[jm]][i]) for i in range(3))
import os
r0, r0p, ra_, rb, rcp, rc = [float(v) for v in os.environ.get("RADII", "20,24,28.9,34.7,37,50").split(",")]
print("radii", r0, r0p, ra_, rb, rcp, rc)
out = {}
for k in ks:
    t0 = time.time(); K = kernels(k)
    S1 = Ring(rcp, rc, k, Ufun, wake=False); S2 = Ring(r0, r0p, k, Ufun, wake=True)
    a = assemble_L2(S1, schur(S1, K, 1, rb), True, pratio=rb/rcp)
    b_loc = assemble_L2(S2, schur(S2, K, ra_, rc), True, pratio=r0p/ra_)
    b_S1 = assemble_L2(S2, schur(S2, K, rcp, rc), True, pratio=r0p/rcp)
    Tw = Ring(r0, rb, k, Ufun, wake=False, nr=8, wakeonly=True); Tw.wo = True
    cw_loc = assemble_L2(Tw, schur(Tw, K, ra_, rc), False, True); cw_S1 = assemble_L2(Tw, schur(Tw, K, rcp, rc), True, True)
    out[k] = dict(a=a, b_loc=b_loc, b_S1=b_S1, cw_loc=cw_loc, cw_S1=cw_S1)
    print(f"k={k:3d} l={S1.l:.3f} | a (=y_b) = {a:8.3f} | b_loc {b_loc:8.3f} b_S1 {b_S1:8.3f} cw_loc {cw_loc:8.3f} cw_S1 {cw_S1:8.4f} | P0 ~ a*(b_S1+cw_S1) = {a*(b_S1+cw_S1):8.3f}  ({time.time()-t0:.0f}s)", flush=True)
json.dump(out, open('rc_ring_layout_' + os.environ.get('RADII','base').replace(',','_') + '.json', 'w'), indent=1)
