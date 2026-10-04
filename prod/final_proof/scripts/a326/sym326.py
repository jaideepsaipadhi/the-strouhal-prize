"""326 (a): the k != 0 symbol remainder of row B at production M, per k, measured on EXACT band-limited exterior data
(float PDE reference ref326_pde, independent of Bessel functions; IND -- the arb version is dtnk_326.py + defect326.py).
For unit traces om = e_{m'} (|m'| <= M) and om_r = X_k e_{m'} (X_k from the reference):
   rel(m') = ||symbol row B_k(e_{m'}, X_k e_{m'})|| / (R ||X_k e_{m'}||)      (the defect the production row commits)
   opnorm  = ||B_k(I, X_k)||_2 / (R ||X_k||_2),  D_k := B_k(I, X_k)/R saved (r_DtN,k = R D_k om_h,k on the orbit)
   oob c_k(m') = ||(I - P_M) X_k e_{m'}||  (r_trunc,k <= sum c_k(m') |om_h,k,m'|)
usage: python3 sym326.py M R Omega k1,k2,.. [L=8] [Nr=96] [Mref=1024] [--out=sym326_M128.npz]"""
import sys, os, time
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "gal"))
os.environ["GAL_DTN_K0"] = "off"
import gal_bc as gb
import ref326_pde as rp
args = [a for a in sys.argv[1:] if not a.startswith("--")]
opts = dict(a[2:].split("=") for a in sys.argv[1:] if a.startswith("--"))
M, R, Om = int(args[0]), float(args[1]), float(args[2])
ks = [int(v) for v in args[3].split(",")]
L = float(args[4]) if len(args) > 4 else 8.0
Nr = int(args[5]) if len(args) > 5 else 96
Mref = int(args[6]) if len(args) > 6 else 1024
Re = 65.0
cl = gb.Closure(M, R=R, Re=Re, wake_source=False, dtn="symbol")
N = 2 * M + 1
out = {}
for k in ks:
    t = time.time()
    X, _ = rp.ref_dtn(M, R, Re, L, Nr, Mref, s=1j * k * Om)
    Xall = rp.ref_dtn.Xall
    X2, _ = rp.ref_dtn(M, R, Re, L + 4, Nr + 32, Mref, s=1j * k * Om)
    spread = np.abs(X2 - X).max() / np.abs(X).max()
    rows = cl.rows_from_omega(k, Om, np.eye(N), X.T)              # row b: symbol row B on (e_{m'}, X e_{m'}), m' = b - M
    rel = np.linalg.norm(rows, axis=1) / (R * np.linalg.norm(X.T, axis=1))
    opn = np.linalg.norm(rows, 2) / (R * np.linalg.norm(X, 2))
    inb = np.abs(np.arange(-Mref, Mref + 1)) <= M
    coup = np.linalg.norm(Xall[~inb], axis=0)
    oobr = coup / np.linalg.norm(Xall[inb], axis=0)
    Dk = rows.T / R                                                 # D_k[m, m'] : row-B defect / R per unit trace
    out["D%d" % k], out["c%d" % k], out["rel%d" % k] = Dk, coup, rel
    pick = [m for m in (0, 1, 4, 16, 32, 64, 96, M - 4, M - 1, M) if 0 <= m <= M]
    print("[326 sym] k=%d Omega=%.10g M=%d R=%g  ref spread (L,Nr) %.1e  |X|max %.4g  [%.1fs]" % (
        k, Om, M, R, spread, np.abs(X).max(), time.time() - t), flush=True)
    print("   symbol defect rel(m'): " + "  ".join("%d:%.2e" % (m, rel[M + m]) for m in pick))
    print("   max_{m'<=64} %.3e   max_all %.3e   opnorm ||D_k||_2/||X_k||_2 %.3e   ||D_k||_2 %.3e" % (
        rel[M - 64:M + 65].max() if M >= 64 else rel.max(), rel.max(), opn, np.linalg.norm(Dk, 2)))
    print("   oob c_k(m')/|P_M om_r|: " + "  ".join("%d:%.2e" % (m, oobr[M + m]) for m in pick), flush=True)
fn = opts.get("out", "sym326_M%d_R%g.npz" % (M, R))
np.savez(fn, M=M, R=R, Omega=Om, ks=np.array(ks), **out)
print("[326 sym] saved", fn)
