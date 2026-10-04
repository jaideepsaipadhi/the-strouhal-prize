"""tr_validate.py: fast_block == gal_jac.block (bm=None) at 16,10,8,2 on the truncated real orbit; adjoint checks."""
import time, numpy as np
import tr_common as T
core, c, Om, size = T.load(8, 2)
for (k, kp) in [(0, 0), (1, 1), (2, 1)]:
    t = time.time(); Bf = T.fast_block(core, c, Om, k, kp); tf = time.time() - t
    t = time.time(); Bs = T.gj.block(core, c, Om, k, kp).toarray(); ts = time.time() - t
    print("block(%d,%d): max|diff|/max|B| = %.2e  (fast %.1fs, gal_jac %.1fs)" % (k, kp, np.abs(Bf - Bs).max() / np.abs(Bs).max(), tf, ts), flush=True)
F = T.FluxOps(core)
rng = np.random.default_rng(1)
N = core.n * (2 * core.M + 1)
cv = rng.standard_normal(N) + 1j * rng.standard_normal(N); y = rng.standard_normal(2 * len(F.r) * F.Nth)
print("S adjoint: %.2e" % (abs(np.vdot(y, F.S(cv)) - np.vdot(F.SH(y), cv)) / abs(np.vdot(y, F.S(cv)))))
g = rng.standard_normal(4 * len(F.r) * F.Nth)
print("P adjoint: %.2e" % (abs(np.vdot(cv, F.P(g)) - np.vdot(F.PH(cv), g)) / abs(np.vdot(cv, F.P(g)))))
# P consistency: a smooth flux G -> rows should equal <div G, A phi> computed via core.pairing (div in polar frame)
