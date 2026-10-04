"""68: Euclidean (coefficient l2) per-harmonic picture: sigma_min(J_kk), ||J_kq||_2, and ||J_kk^-1 J_kq||_2 vs k, |k-q|.
Tests whether the one-step BJ coupling decays like 1/(k Omega) at larger k in a norm without the sup/far-field W weight."""
import sys, os, numpy as np
_a = sys.argv; sys.argv = _a[:3] + ['none']
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'd2b_test.py')).read().split("t = time.time(); Ji = np.linalg.inv(Jb)")[0])
allk = list(range(K+1))
for k in allk:
    bk = blocks[k]; Jkk = Jb[np.ix_(bk, bk)]; smin = np.linalg.svd(Jkk, compute_uv=False)[-1]; Pk = np.linalg.inv(Jkk)
    row = []
    for d in (1, 2, 4, 8):
        q = k-d if k-d >= 0 else None
        if q is None: row.append("   --   "); continue
        row.append("%.1e/%.1e" % (np.linalg.norm(Jb[np.ix_(bk, blocks[q])], 2), np.linalg.norm(Pk @ Jb[np.ix_(bk, blocks[q])], 2)))
    print("k=%2d  1/smin(J_kk)=%.2e  ||J_kk||_2=%.2e  [||J_k,k-d||_2 / ||J_kk^-1 J_k,k-d||_2 for d=1,2,4,8]: %s" % (
        k, 1/smin, np.linalg.norm(Jkk, 2), "  ".join(row)), flush=True)
