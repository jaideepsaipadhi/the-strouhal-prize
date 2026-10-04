"""bcr_common.py -- shared loader for doc 136 (bordered coupled core, BCR).  Read-only use of scripts/gal."""
import os, sys, json, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "gal"))
import gal_core as gc, gal_fourier as gf, gal_jac as J

ORB = {8: "/root/cyl/dnsval/pol_k8.npz", 16: "/root/cyl/dnsval/pol_k16.npz"}

def load(K):
    d = np.load(ORB[K])
    meta = json.loads(str(d["meta"]))
    s = meta["size"]
    size = f"{s['elems']},{s['p']},{s['M']},{s['K']}"
    x, xref = d["x"], d["xref"]
    gc.set_phase_ref(size, gc.unpack_x(xref, size)[0])
    C = gc._core_for(size)
    c, Om = gc.unpack_x(x, size)
    return size, x, C, c, Om

if __name__ == "__main__":
    for K in (8, 16):
        size, x, C, c, Om = load(K)
        r = gc.residual(x, size) if hasattr(gc, "residual") else None
        print(f"K={K} size={size} n={C.n} Om={Om:.8f} |R|={np.linalg.norm(r) if r is not None else 'na':.3e}")
        a = np.sqrt((abs(c) ** 2).sum(-1))                  # (2K+1, 2M+1)
        M = C.M
        for q in range(0, min(K, 6) + 1):
            row = a[K + q]
            print(f"  |c_{q}| total {np.linalg.norm(row):.3e}  m-profile |m|=0,1,2,4,8,16,24,32,48:",
                  " ".join(f"{np.hypot(row[M+m], row[M-m]):.1e}" for m in (0,1,2,4,8,16,24,32,48)))
        print("  harmonic norms |c_k|:", " ".join(f"{np.linalg.norm(a[K+q]):.2e}" for q in range(K + 1)))
        t = time.time(); B = J.block(C, c, Om, 1, 1, 8); print(f"  block(1,1,bm=8) {time.time()-t:.1f}s nnz {B.nnz}")
