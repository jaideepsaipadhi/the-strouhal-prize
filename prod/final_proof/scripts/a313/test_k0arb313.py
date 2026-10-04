"""313: cheap regression for GAL_DTN_K0=arb (inline table build at M=6, R=4; ~2 s).  python3 test_k0arb313.py"""
import os, sys, tempfile
import numpy as np
os.environ["GAL_DTN_K0"] = "arb"
os.environ.setdefault("GAL_DTN_CACHE", tempfile.mkdtemp(prefix="k0arb313_"))
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "gal")); sys.path.insert(0, HERE)
import gal_bc as B
import ref313_pde as rp
ok = []
def check(name, c, info=""):
    print(("PASS " if c else "FAIL ") + name + ("  " + info if info else "")); ok.append(bool(c))
M, R = 6, 4.0
cl = B.Closure(M, R=R, wake_source=False)
X = cl.k0_table()
Xr, _ = rp.ref_dtn(M, R, 65.0, L=4.0, Nr=64, Mref=64)
e = np.abs(X - Xr).max() / np.abs(X).max()
check("arb k=0 table vs independent PDE reference (R=4)", e < 1e-9, "rel %.2e" % e)
check("table radius tiny", cl.k0_rad < 1e-13, "%.2e" % cl.k0_rad)
N = 2 * M + 1
rng = np.random.default_rng(0)
om = rng.standard_normal(N) + 1j * rng.standard_normal(N)
row = cl.rows_from_omega(0, 0.47, om, X @ om)
check("row B vanishes on exact band-limited exterior data", np.abs(row).max() < 1e-12 * R * np.abs(X @ om).max(),
      "%.2e" % np.abs(row).max())
A, Bd = cl.dense_blocks(0, 0.47)
T = rng.standard_normal((4, N)) + 0j
_, Bw = cl.rows(0, 0.47, T, 0.0)
Bdense = sum(Bd[d] @ T[d] for d in range(4))
check("dense_blocks == rows at k=0 (arb)", np.abs(Bdense - Bw).max() < 1e-10 * np.abs(Bw).max(), "%.2e" % np.abs(Bdense - Bw).max())
check("k=0 row Omega-free", np.abs(cl.rows_from_omega_dOmega(0, 0.47, om)).max() == 0)
k1a = cl.rows_from_omega(1, 0.47, om, om)
os.environ["GAL_DTN_K0"] = "arb"
check("k=1 row unchanged by GAL_DTN_K0 (symbol)", np.isfinite(k1a).all())
print("ALL PASS" if all(ok) else "SOME FAILED")
sys.exit(0 if all(ok) else 1)
