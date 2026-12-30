"""920: the weights of the second program at random points against the majorants of the first one (W_*.npz of w917.py; the only script here that reads files of the first program).
On every cell of the first program the form  Waa a^2 + Wbb b^2 + Wcc chi^2 + 2 Wac a chi  must be at least the weights of the second program, and the factor p of Lemma 5 at most the true one.
usage: compare_weights.py DIR"""
import sys
import numpy as np
from numpy.polynomial.legendre import legvander
from formM import *
import dual2

D = sys.argv[1]
F, Sol = flow2.orbit(), dual2.Solutions()
rng = np.random.default_rng(2)
for g, name in [q for q in (('near', 'near2'), ('boxa', 'boxa'), ('boxb', 'boxb'), ('far', 'boxeta3'), ('V', 'V28z')) if len(sys.argv) < 3 or q[0] in sys.argv[2:]]:
    z = np.load('%s/W_%s.npz' % (D, name))
    t, P = z['t'], z['P']
    n = 0
    low, ratio, pfac, wt = np.inf, [], -np.inf, np.inf
    for ra in np.unique(t[:, 0]):
        idx = np.where(t[:, 0] == ra)[0]
        rb = t[idx[0], 1]
        idx = idx[t[idx, 1] == rb]
        if len(idx) > 6:
            idx = rng.choice(idx, 6, replace=False)
        for j in idx:
            if ra >= 1e7:
                continue
            s = Strip(F, np.log(ra), np.log(rb), t[j, 2:4], nq=5, ns=16, Sol=Sol if g == 'near' and ra < 12441 * (1 - 1e-9) else None)
            x, y = 2 * (np.log(s.r[0]) - np.log(ra)) / np.log(rb / ra) - 1, 2 * (s.th[0] - t[j, 2]) / (t[j, 3] - t[j, 2]) - 1
            W1 = np.einsum('cij,pi,pj->cp', P[j], legvander(x, P.shape[2] - 1), legvander(y, P.shape[3] - 1))
            if g == 'V':
                _, sj = s.strain_norms()
                low = min(low, (W1[0] - KS * sj[5][0]).min())
                T = timefunctions(KF, 96)[1:]               # for k = 5 the first program takes the largest value of the whole oscillating part of S, which is at most s_1
                top = np.sqrt((s.hrq[0][:, 1:] @ T) ** 2 + ((s.hqq - s.hrr)[0][:, 1:] / 2 @ T) ** 2).max()
                wt = min(wt, min((t[j, 4 + k] - KS * LAMBDA[k - 1] * sj[5 - k][0].max()) for k in range(1, 5)), t[j, 9] - KS * top)
                n += 1
                continue
            A = np.zeros((len(x), 3, 3))
            A[:, 0, 0], A[:, 1, 1], A[:, 2, 2] = W1[0], W1[1], W1[2] / s.r[0] ** 2
            A[:, 0, 2] = A[:, 2, 0] = W1[3] / s.r[0]
            B = 0
            for k, L in weight_parts(s, g, K_in_t10=True).items():          # the first program has the cut-off K in t_10
                for v, f in L:
                    B = B + (f / TJ[g][k])[..., None, None] * v[..., :, None] * v[..., None, :]
            B = B[0]
            d = 1 / np.sqrt(np.maximum(np.einsum('pii->pi', A), 1e-300))
            w = np.linalg.eigvalsh((A - B) * d[:, :, None] * d[:, None, :])
            on = np.einsum('pii->pi', B).max(1) > 0
            if on.any():
                low = min(low, w[on, 0].min())
                ratio += list((np.einsum('pii,p->p', B[:, :2, :2], np.ones(len(x))) / np.maximum(np.einsum('pii->p', A[:, :2, :2]), 1e-300))[on])
            pfac = max(pfac, (t[j, 4] / s.p(SIGMA[g])[0]).max())
            n += 1
    if g == 'V':
        print('V     %d cells: smallest value of (majorant - kappa_S s_6) %.1e , of the weights of the harmonics 1-5 %.1e' % (n, low, wt), flush=True)
    else:
        print('%-5s %d cells: smallest eigenvalue of majorant - weights (scaled) %.1e ;  weights/majorant (a^2, b^2): mean %.2f, largest %.3f ;  first p / second p <= %.6f' % (g, n, low, np.mean(ratio), max(ratio), pfac), flush=True)
