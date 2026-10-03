"""326 (a): checks of the arb k != 0 table against the independent PDE reference (ref326_pde): X_k and dX_k/dOmega
(central FD of the reference in Omega).  usage: python3 test_k326.py M R k Omega [L=4] [Nr=64] [Mref=64] [--procs=2]"""
import sys, os, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import dtnk_326 as T, ref326_pde as rp
args = [a for a in sys.argv[1:] if not a.startswith("--")]
opts = {a.split("=")[0]: a.split("=")[1] for a in sys.argv[1:] if a.startswith("--") and "=" in a}
M, R, k, Om = int(args[0]), float(args[1]), int(args[2]), float(args[3])
L = float(args[4]) if len(args) > 4 else 4.0
Nr = int(args[5]) if len(args) > 5 else 64
Mref = int(args[6]) if len(args) > 6 else 64
out, meta, _ = T.build(M, R, k, Om, procs=int(opts.get("--procs", "2")), deriv=True, verbose=False)
X, dX = out["X"], out["dX"]
Xr, _ = rp.ref_dtn(M, R, 65.0, L, Nr, Mref, s=1j * k * Om)
h = 1e-4
Xp, _ = rp.ref_dtn(M, R, 65.0, L, Nr, Mref, s=1j * k * (Om + h))
Xm, _ = rp.ref_dtn(M, R, 65.0, L, Nr, Mref, s=1j * k * (Om - h))
dXr = (Xp - Xm) / (2 * h)
e = np.abs(X - Xr).max() / np.abs(X).max()
ed = np.abs(dX - dXr).max() / np.abs(dX).max()
print("[326 test] M=%d R=%g k=%d Omega=%r: max rad %.2e  drad %.2e | X vs PDE ref rel %.2e | dX/dOmega vs ref FD(h=1e-4) rel %.2e"
      " | max|X| %.4g max|dX| %.4g | %.1fs" % (M, R, k, Om, meta["max_rad"], meta["max_drad"], e, ed, np.abs(X).max(),
                                               np.abs(dX).max(), meta["seconds"]))
ok = e < 1e-9 and ed < 1e-5 and meta["max_rad"] < 1e-13
print("PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
