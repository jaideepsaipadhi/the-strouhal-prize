"""bc_full.py -- doc 123, matrix-free probes of the bordered Jacobian at the production-like sandbox orbit
(16,10,48,K), where J_b (N = 1e5..2e5) cannot be formed densely.

usage: python3 bc_full.py ORBIT.npz OUT.npz [--rtol 1e-6]
  y = dx/dRe  (J_b y = -dR/dRe, right-preconditioned deflated GMRES with gal_pc 'oseen' PC, as gal_newton)
  ||J_b^{-1}|| >= ||y|| / ||dR/dRe||  (lower bound on the bordered inverse in packed ell^2)
  Rayleigh quotients ||J_b v||/||v|| for v = y, the Landau vector a = |k| c_k, the translation t
  |k|-energy of y, dOmega/dRe, dSt/dRe.  Saves y for K=8 vs K=16 comparison.
"""
import sys, os, json, time, argparse
import numpy as np
import bc_lib as B
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "gal"))
import gal_newton as gn   # noqa: E402
import gal_pc              # noqa: E402
import gal_jac as J        # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("orbit"); ap.add_argument("out")
    ap.add_argument("--rtol", type=float, default=1e-6)
    a = ap.parse_args()
    t0 = time.time()
    x, size, meta = B.load_orbit(a.orbit)
    B.remember_ref(x, size)
    C = B.gc._core_for(size)
    K = C.K
    R = B.gc.residual(x, size)
    g = B.dR_dRe(x, size)
    print(f"[bc_full] {size} N={len(x)} |R|={np.linalg.norm(R):.3e} |dR/dRe|={np.linalg.norm(g):.3e}", flush=True)
    pc = gal_pc.make_pc(x, size, memcap_gb=5, mode="oseen")
    print(f"[bc_full] PC built {time.time()-t0:.0f}s", flush=True)
    Jv = lambda v: J.jac_action(x, v, size)
    AP = lambda s: Jv(pc.apply(s))
    cnt = [0]
    def cb(r):
        cnt[0] += 1
        if cnt[0] % 50 == 0:
            print(f"   gmres {cnt[0]} rel~{r:.2e} {time.time()-t0:.0f}s", flush=True)
    s, its, est = gn.gmres_defl(AP, -g, a.rtol, restart=300, maxiter=900, defl=gn.Deflation(60), callback=cb)
    y = pc.apply(s)
    lres = np.linalg.norm(Jv(y) + g) / np.linalg.norm(g)
    am, t = B.amp_vector(x, size), B.translation(x, size)
    kk = np.concatenate([np.repeat(gal_pc._slot_order(gal_pc._pack_maps(K, C.M)[0], K, C.M)[1], C.n), [-1]])
    ke = {str(k): float(np.sum(y[kk == k] ** 2) / np.sum(y ** 2)) for k in range(K + 1)}
    ke["Om"] = float(y[-1] ** 2 / np.sum(y ** 2))
    v1 = np.where(kk == 1, x, 0.0)            # the k = 1 part of the orbit (Landau amplitude at fixed mean)
    r1 = Jv(v1)
    kslice = {str(k): float(np.linalg.norm(r1[kk == k])) for k in range(K + 1)}
    ray = lambda v: float(np.linalg.norm(Jv(v)) / np.linalg.norm(v))
    out = dict(size=size, N=len(x), resid=float(np.linalg.norm(R)), dRdRe=float(np.linalg.norm(g)),
               gmres_its=its, lin_rel=float(lres), y_norm=float(np.linalg.norm(y)),
               inv_lower=float(np.linalg.norm(y) / np.linalg.norm(g)),
               dOm_dRe=float(y[-1]), dSt_dRe=float(y[-1] / (2 * np.pi) * 2),
               y_kenergy=ke, cos_y_amp=float(abs(y @ am) / np.linalg.norm(y) / np.linalg.norm(am)),
               cos_y_t=float(abs(y @ t) / np.linalg.norm(y) / np.linalg.norm(t)),
               ray_y=ray(y), ray_amp=ray(am), ray_t=ray(t), Jc1_by_k=kslice, c1_norm=float(np.linalg.norm(v1)), Omega=float(x[-1]), t=time.time() - t0)
    print(json.dumps(out), flush=True)
    np.savez(a.out, y=y, x=x, meta=json.dumps(dict(size=size)), out=json.dumps(out))


if __name__ == "__main__":
    main()
