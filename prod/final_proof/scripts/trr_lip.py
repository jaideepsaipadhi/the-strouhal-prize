"""trr_lip.py (140) -- discrete Lip constant of DF in the 140 norms (X = ||zeta||_{L2}, Y = projected L2 momentum):
  L_disc(M) = sup_h ||B(h,h)||_Y / ||h||_X^2 ,  B(h,h) = Galerkin rows of (-zeta u_th, zeta u_r)  (quadratic part of F),
so ||DF(x+h)-DF(x)|| <= 2 L_disc ||h||.  Estimated by random search + fixed-point ascent (LOWER bound on the discrete sup;
grows with resolution since ||u||_inf is not controlled by ||zeta||_{L2} in 2D).  Dirichlet edge (trace dofs zero).
Usage: python3 trr_lip.py M K ntrials
"""
import os, sys, json
os.environ.setdefault("OMP_NUM_THREADS", "1")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import trr_core as T
import gal_core as gc, gal_fourier as gf

M, K, NT = (int(a) for a in sys.argv[1:4])
size = "16,10,%d,%d" % (M, K)
core = gc._core_for(size)
n = core.n
ti = np.asarray(core.basis.trace_idx)
keep = np.setdiff1d(np.arange(n), ti)
GX, GY = T.grams(core, 0.0)
GYi = [np.linalg.inv(g[np.ix_(keep, keep)]) for g in GY]


def xnorm(h):
    return np.sqrt(sum(np.real(np.einsum("ki,ij,kj->", h[:, m].conj(), GX[m], h[:, m])) for m in range(2 * M + 1)))


def quad_rows(h):
    R = np.zeros_like(h)
    for s in range(0, len(core.rq), core.chunk):
        r, w = core.rq[s:s + core.chunk], core.wq[s:s + core.chunk]
        ur, ut, z, _ = core.fields(h, r)
        Nr = -gf.product(z, ut, K, M); Nt = gf.product(z, ur, K, M)
        Ar, At = core.test_fields(r)
        W = (2 * np.pi * w * r)[None, None, :]
        R += np.einsum("kmq,mqj->kmj", Nr * W, Ar.conj()) + np.einsum("kmq,mqj->kmj", Nt * W, At.conj())
    return R


def ynorm(R):
    return np.sqrt(sum(np.real(np.einsum("ki,ij,kj->", R[:, m][:, keep].conj(), GYi[m], R[:, m][:, keep]))
                       for m in range(2 * M + 1)))


rng = np.random.default_rng(1)
best, hist = 0.0, []
for t in range(NT):
    h = rng.standard_normal((2 * K + 1, 2 * M + 1, n)) + 1j * rng.standard_normal((2 * K + 1, 2 * M + 1, n))
    # localize in r (random element window) to probe concentrated fields
    e = core.basis.elem_of
    lo = rng.integers(0, 10)
    mask = np.array([1.0 if lo <= e(j) <= lo + rng.integers(0, 4) else 0.0 for j in range(n)])
    h = gf.make_real(h * mask[None, None, :] * (1 + 0 * mask))
    h[:, :, ti] = 0
    q = ynorm(quad_rows(h)) / xnorm(h) ** 2
    hist.append(float(q))
    best = max(best, q)
rand_best = best
# structured probes: two real modes (k1,m1),(k2,m2) with wall/near-wake radial bumps
b = core.basis
best_s, arg = 0.0, None
for r0 in (1.05, 1.2, 2.0):
    for wd in (0.03, 0.1, 0.5):
        prof = b.project(lambda r: (r - 1) ** 2 * np.exp(-((r - r0) / wd) ** 2))
        prof[ti] = 0
        for (k1, m1, k2, m2) in [(0, 1, 0, 2), (0, 1, 1, 1), (0, 0, 0, 1), (0, 4, 0, 8)]:
            if max(abs(m1), abs(m2)) > M or max(abs(k1), abs(k2)) > K:
                continue
            for ph in (1.0, 1j):
                h = np.zeros((2 * K + 1, 2 * M + 1, n), complex)
                h[K + k1, M + m1] += prof
                h[K + k2, M + m2] += ph * prof
                h = gf.make_real(h)
                q = ynorm(quad_rows(h)) / xnorm(h) ** 2
                if q > best_s:
                    best_s, arg = float(q), (r0, wd, k1, m1, k2, m2, str(ph))
print(json.dumps(dict(M=M, K=K, trials=NT, L_disc_lower_random=rand_best, L_disc_lower_structured=best_s, argmax=arg)))
