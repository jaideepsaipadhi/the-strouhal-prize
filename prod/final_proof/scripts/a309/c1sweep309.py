"""309: exterior K* with the DTN m = 0 edge (GAL_BC_M0=DTN): c1 = ||Pi1||_{m=0, free edge} and e-row loc coefficient
for the free edge, everything else = sweep260 (C2 adopted variant).  Inputs (arb, rerun here via c1_260_arb/leak260_arb, CUT=5):
  c1   0F (D)  1.34647429487 +/- 3.1e-12      DTN (N) 1.41259776637 +/- 1.1e-12   (C1 cut: 1.34235915305 / 1.40899391969)
  e-row loc m=0: 0F 0.202013, DTN 0.194099; m>=1 sup 0.191869 (unchanged: m>=1 rows are identical in both modes)
  => E_RING(DTN) = max(0.194099, 0.191869) = 0.194099.
c_z, c_ee, e_z attained at m = 1 (249/260) -> unchanged by the m = 0 edge (their m = 0 entries: see 309 sec.1.3).
Float sweep, IND (as 260).  usage: OMP_NUM_THREADS=1 python3 c1sweep309.py [Omega=0.4355]"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
sys.argv = sys.argv[:2]
import sweep260 as S
V = {
 '260 adopted (C2, 0F, c1 1.346475, e_ring 0.202013)': ((5, 4.79775, 5, 1.36497, 1.346475, 12.8852, 12.0415), 0.202013),
 '309 DTN (C2, c1 1.412598, e_ring 0.194099)':         ((5, 4.79775, 5, 1.36497, 1.412598, 12.8852, 12.0415), 0.194099),
 '309 DTN, c1 only (e_ring kept 0.202013)':            ((5, 4.79775, 5, 1.36497, 1.412598, 12.8852, 12.0415), 0.202013),
 '249-style C1 0F (c1 1.3424) [reference]':            ((3, 4.1300, 3, 1.1936, 1.3424, 12.8348, 12.0415), 0.185148),
 '249-style C1 DTN (c1 1.40900) [reference]':          ((3, 4.1300, 3, 1.1936, 1.409, 12.8348, 12.0415), 0.177895),
}
import numpy as np
for nm, (v, er) in V.items():
    S.E_RING = er
    k2, k0 = S.thresh(v, 2.5, 0.0), S.thresh(v, 2.5, 1.0)
    kk = np.geomspace(k0, 1e10, 200); vals = [S.coreE(K, v, 1.0)*S.ext(K, v)[0] for K in kk]
    print(f"{nm}: xy<=2.5: {k2:.4e} (W2) / {k0:.4e} (W0); xy<=2.0: {S.thresh(v,2.0,0.0):.4e} / {S.thresh(v,2.0,1.0):.4e}; "
          f"mono {all(np.diff(vals)<0)}; dw/lam at K*(W2) {S.ext(k2, v)[4]:.4f} (W0) {S.ext(k0, v)[4]:.4f}")
