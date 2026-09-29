"""trr_ynorm.py (140) -- convert the Galerkin residual |R| (packed l2, what gal_newton prints) of pol_k16 into the
140 Y-norm (L2 momentum residual projected on the test space, Riesz via the test-velocity Gram), and
report the spectral-truncation proxy (share of x-bar in the last m / k shells, X-norm = ||zeta||_{L2}).
Usage: python3 trr_ynorm.py
"""
import os, sys, json
os.environ.setdefault("OMP_NUM_THREADS", "1")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import trr_core as T
import gal_core as gc, gal_fourier as gf

d = np.load(T.ORB, allow_pickle=True)
size = "16,10,48,16"
x = d["x"]
core = gc._core_for(size)
c, Om = gc.unpack_x(x, size)
gc.set_phase_ref(size, c)
Rp = gc.residual(x, size)
R = gf.unpack(np.asarray(Rp[:-1]).reshape(-1, core.n), core.K, core.M, -1)
n = core.n
ti = np.asarray(core.basis.trace_idx)
keep = np.setdiff1d(np.arange(n), ti)
GX, GY = T.grams(core, 0.0)
yn2 = 0.0
xn2_k = np.zeros(core.K + 1)
xn2_m = np.zeros(core.M + 1)
for mi in range(2 * core.M + 1):
    G = GY[mi][np.ix_(keep, keep)]
    Rm = R[:, mi, keep]                        # (2K+1, nk)
    sol = np.linalg.solve(G, Rm.T)
    yn2 += float(np.real(np.sum(Rm.conj().T * sol)))
    cm = c[:, mi, :]
    e = np.real(np.einsum("ki,ij,kj->k", cm.conj(), GX[mi], cm))
    m = abs(mi - core.M)
    xn2_m[m] += e.sum()
    for k in range(-core.K, core.K + 1):
        xn2_k[abs(k)] += e[k + core.K]
out = dict(packed_R=float(np.linalg.norm(Rp)), packed_R_field=float(np.linalg.norm(Rp[:-1])),
           R_trace_rows=float(np.linalg.norm(R[:, :, ti])), Y_norm_galerkin_rows=float(np.sqrt(yn2)),
           Y_over_packed=float(np.sqrt(yn2) / max(np.linalg.norm(Rp[:-1]), 1e-300)),
           X_norm_xbar=float(np.sqrt(xn2_m.sum())),
           rel_shell_m=[float(np.sqrt(xn2_m[m] / xn2_m.sum())) for m in (8, 16, 24, 32, 40, 44, 48)],
           rel_shell_k=[float(np.sqrt(xn2_k[k] / xn2_k.sum())) for k in (1, 2, 4, 8, 12, 14, 16)])
print(json.dumps(out, indent=1))

# where does the top m-shell live?  zeta energy of |m| >= 40 per radial window
r, w = core.rq, core.wq
b = core.basis
P0, P1, P2 = (b.eval(r, dd) for dd in range(3))
edges = [1, 2, 5, 10, 20, 40, 70, 100.0001]
top = np.zeros(len(edges) - 1); allm = np.zeros(len(edges) - 1)
for mi in range(2 * core.M + 1):
    m = mi - core.M
    z = -(c[:, mi, :] @ (P2 + P1 / r[:, None] - m * m * P0 / r[:, None] ** 2).T)   # (2K+1, nq)
    e = np.sum(np.abs(z) ** 2, 0) * 2 * np.pi * w * r
    for i in range(len(edges) - 1):
        s = e[(r >= edges[i]) & (r < edges[i + 1])].sum()
        allm[i] += s
        if abs(m) >= 40:
            top[i] += s
print(json.dumps(dict(windows=edges, frac_top_shells_by_window=(np.sqrt(top / allm.sum())).tolist(),
                      frac_all_by_window=(np.sqrt(allm / allm.sum())).tolist())))
