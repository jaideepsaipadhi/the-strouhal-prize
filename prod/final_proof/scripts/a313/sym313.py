"""313 (a): what the exact k = 0 row replaces.  On band-limited exterior data (unit traces om = e_{m'}, |m'| <= M; exact
om_r = X0 e_{m'} from the arb table), evaluate (i) the production SYMBOL row B at k = 0 (gal_bc.Closure, dtn='symbol'),
relative to R |X0 e_{m'}| -- the defect the arb row removes; (ii) the out-of-band coupling ||(I - P_M) X e_{m'}|| /
||P_M X e_{m'}|| from the PDE reference (ref313_pde), i.e. the om_r content the exterior field has above M (edge part of
the angular truncation).  usage: python3 sym313.py TABLE.npz [L=8] [Nr=96] [Mref=768]"""
import sys, os, json
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "gal"))
os.environ["GAL_DTN_K0"] = "off"
import gal_bc as gb
import ref313_pde as rp
d = np.load(sys.argv[1], allow_pickle=True)
X, meta = d["X"], json.loads(str(d["meta"]))
M, R, Re = meta["M"], meta["R"], meta["Re"]
L = float(sys.argv[2]) if len(sys.argv) > 2 else 8.0
Nr = int(sys.argv[3]) if len(sys.argv) > 3 else 96
Mref = int(sys.argv[4]) if len(sys.argv) > 4 else 768
cl = gb.Closure(M, R=R, Re=Re, wake_source=False, dtn="symbol")
N = 2 * M + 1
rows = cl.rows_from_omega(0, 0.47, np.eye(N), X.T)            # row b = symbol row B on trace e_{m'=b-M}
rel = np.linalg.norm(rows, axis=1) / (R * np.linalg.norm(X.T, axis=1))
print("[313 sym] M=%d R=%g: symbol row B (k=0) on exact band-limited exterior data, ||rowB|| / (R ||om_r||) per m':"
      % (M, R))
for mp in sorted(set([0, 1, 2, 4, 8, 16, 32, 64, M // 2, M - 1, M])):
    if mp <= M:
        print("   m'=%4d  %.3e" % (mp, rel[M + mp]))
print("   max over |m'|<=M: %.3e   (in the m-space operator norm: ||rows||_2/(R ||X||_2) = %.3e)" % (
    rel.max(), np.linalg.norm(rows, 2) / (R * np.linalg.norm(X, 2))))
Xr, res = rp.ref_dtn(M, R, Re, L, Nr, Mref)
Xall = rp.ref_dtn.Xall
inb = np.abs(np.arange(-Mref, Mref + 1)) <= M
print("[313 sym] reference (L=%g Nr=%d Mref=%d): max|Xref - Xtab| = %.3e (rel %.3e)" % (
    L, Nr, Mref, np.abs(Xr - X).max(), np.abs(Xr - X).max() / np.abs(X).max()))
oob = np.linalg.norm(Xall[~inb], axis=0) / np.linalg.norm(Xall[inb], axis=0)
for mp in sorted(set([m for m in (0, 1, 4, 16, 32, 64, 96, M // 2, M - 4, M - 1, M) if 0 <= m <= M])):
    print("   out-of-band ||(I-P_M) om_r|| / ||P_M om_r||, m'=%4d: %.3e" % (mp, oob[M + mp]))
coup = np.linalg.norm(Xall[~inb], axis=0)                      # c(m') = ||(I-P_M) X e_m'||  (absolute)
np.savez(os.path.splitext(sys.argv[1])[0] + "_oob313.npz", c=coup, sym_rel=rel, M=M, R=R)
print("   c(m') = ||(I-P_M) X e_m'|| saved (r_trunc <= sum_m' c(m') |om_h,m'|);  c(0) = %.3e, c(M/2) = %.3e, c(M) = %.3e"
      % (coup[M], coup[M + M // 2], coup[-1]))
print("   operator: ||(I-P_M) X P_M||_2 / ||P_M X P_M||_2 = %.3e" % (np.linalg.norm(Xall[~inb], 2) / np.linalg.norm(Xall[inb], 2)))
