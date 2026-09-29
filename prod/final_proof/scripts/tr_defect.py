"""tr_defect.py -- what the real orbit's residual is worth in the data norm of 129 (L2-dual, PDE rows).

(a) At the orbit's own size 16,10,48,16: packed |R| (the gal_newton number) vs the L2-dual data norm per k.
(b) Galerkin-truncation part of Y: residual of x-bar zero-padded / p-embedded into larger spaces
    (16,10,64,20), (16,14,48,16): the rows the orbit does not see.  (Exact embeddings: same nodes.)
Writes tr_defect.json.
"""
import sys, json, time, numpy as np
import tr_common as T
gc, gf = T.gc, T.gf
sys.path.insert(0, T.os.path.join(T.HERE, "gal"))
import gal_newton as gn   # noqa: E402

x0 = np.load(T.ORBIT)["x"]
src = T.ORBIT_SIZE


def dual_norms(size, x, rel=1e-12):
    core = gc._core_for(size)
    c, Om = gc.unpack_x(x, size)
    t = time.time()
    R = core.residual(c, Om)                                # (2K+1, 2M+1, n), trace rows included
    r_pk = np.linalg.norm(gf.pack(R, -1))
    n, M, K = core.n, core.M, core.K
    ti = np.asarray(core.basis.trace_idx)
    keep = np.setdiff1d(np.arange(n), ti[:2])
    r_, w, _ = T._basis_q(core)
    Ar, At = core.test_fields(r_)
    W = T.TWO_PI * w * r_
    Ginv = []
    for mi in range(2 * M + 1):
        a_r, a_t = Ar[mi][:, keep], At[mi][:, keep]
        G = (a_r.conj().T * W) @ a_r + (a_t.conj().T * W) @ a_t
        lam, V = np.linalg.eigh(0.5 * (G + G.conj().T))
        inv = np.where(lam > rel * lam.max(), 1 / np.maximum(lam, 1e-300), 0.0)
        Ginv.append((V * inv) @ V.conj().T)
    perk, trace = {}, {}
    for k in range(K + 1):
        s = 0.0; st = 0.0
        for kk in ({k, -k}):
            for mi in range(2 * M + 1):
                v = R[K + kk, mi, keep]
                s += float(np.real(v.conj() @ Ginv[mi] @ v))
                st += float(np.sum(np.abs(R[K + kk, mi, ti[:2]]) ** 2))
        perk[k], trace[k] = np.sqrt(s), np.sqrt(st)
    return dict(size=size, packed=float(r_pk), dual_L2=perk, trace_l2=trace,
                dual_total=float(np.sqrt(sum(v ** 2 for v in perk.values()))), t=time.time() - t)


out = {}
d = dual_norms(src, x0); out["orbit"] = d
print("[tr_defect] %s packed |R| %.3e  L2-dual (pde rows) %.3e  trace-row l2 %.3e" %
      (src, d["packed"], d["dual_total"], np.sqrt(sum(v ** 2 for v in d["trace_l2"].values()))), flush=True)
print("   per k dual:", " ".join("%d:%.1e" % (k, v) for k, v in d["dual_L2"].items()), flush=True)
for dst in ["16,10,64,20", "16,14,48,16"]:
    x1 = gn.prolong_gal(x0, src, dst)
    d = dual_norms(dst, x1); out[dst] = d
    print("[tr_defect] embedded in %s: packed |R| %.3e  L2-dual %.3e (%.0fs)" % (dst, d["packed"], d["dual_total"], d["t"]), flush=True)
    print("   per k dual:", " ".join("%d:%.1e" % (k, v) for k, v in d["dual_L2"].items()), flush=True)
json.dump(out, open("tr_defect.json", "w"), indent=1, default=float)
