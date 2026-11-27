import os, numpy as np, gal_core as gc
size = os.environ['SZ']; C = gc._core_for(size); b = C.basis
for k in [int(x) for x in os.environ.get('KS', '1,2').split(',')]:
    worst = []
    for e in b.enr_elems:
        a_, b_ = b.elems[e]; x, w = np.polynomial.legendre.leggauss(80); r = a_ + (x + 1) / 2 * (b_ - a_); w = w * (b_ - a_) / 2
        E = b.eval(r, 0, k); cols = [j for j in range(b.n) if np.abs(E[:, j]).max() > 0]
        A = E[:, cols] * np.sqrt(w)[:, None]; A = A / np.linalg.norm(A, axis=0)
        sv = np.linalg.svd(A, compute_uv=False); pc = [i for i, j in enumerate(cols) if j < b.n_poly]; s2 = np.linalg.svd(A[:, pc], compute_uv=False); worst.append((sv[0] / sv[-1], e, len(cols), s2[0] / s2[-1]))
    worst.sort(); print('k=%d cond max %.1e (elem %d, %d cols, poly-only %.1e), median %.1e' % (k, worst[-1][0], worst[-1][1], worst[-1][2], worst[-1][3], worst[len(worst)//2][0]))
