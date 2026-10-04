"""326: cheap regression for GAL_DTN_KNZ=arb (inline k != 0 table builds at M=6, R=4; ~3 s).  python3 test_knz326.py"""
import os, sys, tempfile
import numpy as np
OS = 0.4392314457
os.environ["GAL_DTN_KNZ"] = "arb"
os.environ["GAL_DTN_KNZ_OMEGA"] = repr(OS)
os.environ.setdefault("GAL_DTN_CACHE", tempfile.mkdtemp(prefix="knz326_"))
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "gal")); sys.path.insert(0, HERE)
import gal_bc as B
import ref326_pde as rp
ok = []
def check(name, c, info=""):
    print(("PASS " if c else "FAIL ") + name + ("  " + info if info else "")); ok.append(bool(c))
M, R = 6, 4.0
N = 2 * M + 1
cl = B.Closure(M, R=R, wake_source=False)
rng = np.random.default_rng(0)
om = rng.standard_normal(N) + 1j * rng.standard_normal(N)
for k in (1, -1, 2):
    X, dX, Xr, dXr, Os = cl.k_table(k)
    Xref, _ = rp.ref_dtn(M, R, 65.0, 4.0, 64, 64, s=1j * k * OS)
    e = np.abs(X - Xref).max() / np.abs(X).max()
    check("k=%d table vs PDE reference (incl. k<0 = conj)" % k, e < 1e-9, "rel %.2e" % e)
    row = cl.rows_from_omega(k, OS, om, Xref @ om)
    check("k=%d row B ~ 0 on exact exterior data at Omega*" % k, np.abs(row).max() < 1e-8 * R * np.abs(Xref @ om).max(),
          "%.2e" % (np.abs(row).max() / (R * np.abs(Xref @ om).max())))
    O1 = OS + 1e-3
    X1, _ = rp.ref_dtn(M, R, 65.0, 4.0, 64, 64, s=1j * k * O1)
    r1 = np.abs(cl.rows_from_omega(k, O1, om, X1 @ om)).max() / (R * np.abs(X1 @ om).max())
    check("k=%d Taylor row at Omega*+1e-3: defect O(dOmega^2)" % k, r1 < 1e-5, "%.2e" % r1)
    h = 1e-6
    fd = (cl.rows_from_omega(k, OS + h, om, 0 * om) - cl.rows_from_omega(k, OS - h, om, 0 * om)) / (2 * h)
    an = cl.rows_from_omega_dOmega(k, OS, om)
    check("k=%d dRow/dOmega analytic == FD" % k, np.abs(an - fd).max() < 1e-8 * np.abs(an).max(), "%.2e" % (np.abs(an - fd).max() / np.abs(an).max()))
    A, Bd = cl.dense_blocks(k, OS)
    T = rng.standard_normal((4, N)) + 1j * rng.standard_normal((4, N))
    _, Bw = cl.rows(k, OS, T, 0.0)
    check("k=%d dense_blocks == rows" % k, np.abs(sum(Bd[d] @ T[d] for d in range(4)) - Bw).max() < 1e-10 * np.abs(Bw).max())
os.environ["GAL_DTN_KNZ"] = "off"
try:
    B.knz_dtn_mode(); check("mode change within process refused", False)
except RuntimeError:
    check("mode change within process refused", True)
print("ALL PASS" if all(ok) else "SOME FAILED")
sys.exit(0 if all(ok) else 1)
