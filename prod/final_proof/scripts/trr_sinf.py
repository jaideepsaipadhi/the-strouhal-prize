"""trr_sinf.py (140) -- discrete Sobolev constant S_inf(M,K) = sup_h ||u_h||_{L_inf}/||zeta_h||_{L2} on the Galerkin space
(Dirichlet edge, trace dofs removed): exact via S^2 = (2K+1) max_r sum_m [V_r G_m^{-1} V_r^H + V_t G_m^{-1} V_t^H](r).
Gives the 140-norm Lip UPPER bound  ||B(h,h)||_Y <= ||zeta u||_{L2} <= S_inf ||h||_X^2 .
Usage: python3 trr_sinf.py  (sizes hard-coded)"""
import os, sys, json
os.environ.setdefault("OMP_NUM_THREADS", "1")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, trr_core as T, gal_core as gc
for M, K in ((8, 16), (16, 16), (48, 16), (160, 16)):
    core = gc._core_for("16,10,%d,%d" % (M, K))
    ti = np.asarray(core.basis.trace_idx); keep = np.setdiff1d(np.arange(core.n), ti)
    GX, _ = T.grams(core, 0.0)
    r = np.concatenate([core.rq, [1.0 + 1e-6]])
    P0, P1 = core.basis.eval(r, 0)[:, keep], core.basis.eval(r, 1)[:, keep]
    s = np.zeros(len(r))
    for mi, m in enumerate(core.mv):
        Gi = np.linalg.inv(GX[mi][np.ix_(keep, keep)])
        Vr = 1j * m * P0 / r[:, None]; Vt = -P1
        s += np.real(np.einsum("qi,ij,qj->q", Vr, Gi, Vr.conj()) + np.einsum("qi,ij,qj->q", Vt, Gi, Vt.conj()))
    S = np.sqrt((2 * K + 1) * s)
    print(json.dumps(dict(M=M, K=K, S_inf=float(S.max()), r_at=float(r[S.argmax()]))), flush=True)
