"""920, part 4: lower bound of  int u^T C u  on one cell for ALL fields psi in H^2, for an arbitrary density C >= -const (the method of 909 section 4, Lemma 2;
the polynomials and the partial integrations are those of cell2nd.py of 919).

penalties:  c1 (psi_r^2 - gamma^2 h1^2 psi_rr^2 - gamma^2 h2^2 psi_rq^2),  c2 the same for psi_q,  cv for psi,  and th for phi with grad phi.
Each of them is <= its value on the moments up to degree SD.  With them the density is positive definite at every point; the minimum for given moments is then
explicit (Gram matrix), and what is left is a quadratic form in the data on the boundary of the cell.

quality of a cell: the smallest part of the viscosity eta nu |D2 psi|^2 that is left after the first derivatives and psi have been eliminated at the points."""
import numpy as np
from numpy.linalg import cholesky as chol
from scipy.linalg import cho_factor, cho_solve, cholesky, solve_triangular
from scipy.linalg.blas import dsyrk
from formM import *
import cell2nd
from cell2nd import SD, n1, IN, DATA, ortho, index, data_map, g2, Failed

G4, G3 = g2(SD + 1), g2(SD)
IDX = [np.array(index(g)) for g in range(6)]


def quality(C, visc, nh):
    """C (.., n, n): density with penalties; the first nh rows are second derivatives.  Smallest eigenvalue of the Schur complement / visc, or a negative number"""
    L = C[..., nh:, nh:]
    d = np.sqrt(np.maximum(abs(np.einsum('...ii->...i', L)), 1e-300))
    L = L / d[..., :, None] / d[..., None, :]
    w, U = np.linalg.eigh(L)
    X = (C[..., :nh, nh:] / d[..., None, :]) @ U
    ok = w[..., 0] > 1e-10
    w = np.where(w > 1e-10, w, 1.)
    S = C[..., :nh, :nh] - (X / w[..., None, :]) @ np.swapaxes(X, -1, -2)
    v = np.linalg.eigvalsh(S / visc[..., None, None])[..., 0]
    return np.where(ok, v, np.minimum(v, -1.))


def penalty_diagonal(grp, com, c1, c2, cv, h1, h2):
    """diagonal of the change of C;  c1, c2, cv: arrays over the components"""
    D = np.zeros(len(grp))
    for a, (g, c) in enumerate(zip(grp, com)):
        D[a] = (-c1[c] * G4 * h1 ** 2 if g == RR else -c1[c] * G3 * h2 ** 2 - c2[c] * G3 * h1 ** 2 if g == RQ else -c2[c] * G4 * h2 ** 2 if g == QQ
                else c1[c] - cv[c] * G3 * h1 ** 2 if g == R else c2[c] - cv[c] * G3 * h2 ** 2 if g == Q else cv[c])
    return D


def cell(C, w, xi, h1, h2, visc, base, res, Phi, scan, pfs, tvs, want=.25, sub=None, check=False):
    """C (point, 6 nl, 6 nl), order derivative x component;  w: weights of the points;  xi: Gauss points;  visc = eta nu / r^2 at the points;
    base: size of the negative first-derivative terms (unit of the penalties);  res: reserve |psi_r|^2 + |psi_q|^2 of the components;
    Phi: list of (rows of phi, phi_r, phi_q (point, k, 6 nl), smallest weight of |grad phi|^2)
    returns the matrix on the boundary data and a dictionary"""
    n, N = C.shape[:2]
    nl = N // 6
    hh = max(h1, h2) ** 2
    vary = np.array([np.any(C[:, V * nl + c] != 0) for c in range(nl)])
    units, Pen = [], []
    for f, fr, fq, e in Phi:
        u = e / (G3 * hh)
        units.append(u)
        Pen.append(u * (np.swapaxes(f, 1, 2) @ f - G3 * (h1 ** 2 * np.swapaxes(fr, 1, 2) @ fr + h2 ** 2 * np.swapaxes(fq, 1, 2) @ fq)))
        vary |= np.array([np.any(f[..., V * nl + c] != 0) for c in range(nl)])
    Pen = sum(Pen) if Pen else np.zeros_like(C)
    act = np.array([g * nl + c for g in range(5) for c in range(nl)] + [V * nl + c for c in range(nl) if vary[c]])
    grp, com = act // nl, act % nl
    Ca, Pa = C[:, act][:, :, act], Pen[:, act][:, :, act]
    dd = np.arange(len(act))
    sub = np.arange(n) if sub is None else sub
    nh = 3 * nl
    unit = base + 1e-3 * visc.min() / (G3 * hh)
    fl = 1e-3 * visc.min() / (G3 * hh)

    def penal(t1, t2, tv):
        c1, c2 = [np.maximum(t * unit - res, .1 * t * unit) for t in (t1, t2)]
        return c1, c2, np.where(vary, tv * unit / (G3 * hh), 0.)

    def test(t1, t2, tv, pf):
        B = Ca[sub] + pf * Pa[sub]
        B[:, dd, dd] += penalty_diagonal(grp, com, *penal(t1, t2, tv), h1, h2)
        return quality(B, visc[sub], nh).min()
    best = (-np.inf,)
    for pf in (pfs if Phi else (0.,)):
        for tv in (tvs if vary.any() else (0.,)):
            for t in scan:
                q = test(t, t, tv, pf)
                if q > best[0]:
                    best = (q, t, t, tv, pf)
                if q > want:
                    break
            if best[0] > want:
                break
        if best[0] > want:
            break
    if best[0] <= want:                                   # improve the best one
        for _ in range(3):
            for f in ((1.6, 1, 1, 1), (.6, 1, 1, 1), (1, 1.6, 1, 1), (1, .6, 1, 1), (1, 1, 2, 1), (1, 1, .5, 1), (1, 1, 1, 1.6), (1, 1, 1, .6)):
                p = tuple(a * b for a, b in zip(best[1:], f))
                if p != best[1:]:
                    q = test(*p)
                    if q > best[0]:
                        best = (q,) + p
            if best[0] > want:
                break
    q, t1, t2, tv, pf = best
    info = dict(quality=q, t1=t1, t2=t2, tv=tv, pf=pf)
    if check:
        return None, info
    if q <= 0:
        raise Failed('quality %.3g' % q)
    c1, c2, cv = penal(t1, t2, tv)
    B = Ca + pf * Pa
    B[:, dd, dd] += penalty_diagonal(grp, com, c1, c2, cv, h1, h2)
    use = [(f[:, :, act], pf * u) for (f, _, _, _), u in zip(Phi, units)] if pf > 0 else []
    nq = len(xi)
    pr, pq = ortho(SD + 2, h1, xi), ortho(SD + 2, h2, xi)
    T2 = [(pr[:, None, I[:, 0]] * pq[None, :, I[:, 1]]).reshape(nq * nq, -1) for I in IDX]
    nm = np.array([len(IDX[g]) for g in grp])
    off = np.r_[0, np.cumsum(nm)]
    M = off[-1]
    tot = M + sum(IN * f.shape[1] for f, _ in use)
    try:
        Lc = chol(B)
    except np.linalg.LinAlgError:
        raise Failed('not positive at a point')
    na = len(act)
    G = np.zeros((tot, tot), order='F')
    chunk = max(1, int(3e7 // (na * tot)))
    eye = np.eye(na)
    for s0 in range(0, n, chunk):
        e0 = min(n, s0 + chunk)
        Li = np.linalg.solve(Lc[s0:e0], np.broadcast_to(eye, (e0 - s0, na, na)))
        X = np.zeros((e0 - s0, na, tot))
        for g in range(6):
            a = np.where(grp == g)[0]
            if len(a):
                X[:, :, off[a[0]]:off[a[-1] + 1]] = (Li[:, :, a][..., None] * T2[g][s0:e0][:, None, None, :]).reshape(e0 - s0, na, -1)
        o = M
        for f, _ in use:
            z = Li @ np.swapaxes(f[s0:e0], 1, 2)
            k = z.shape[-1] * IN
            X[:, :, o:o + k] = (z[..., None] * T2[V][s0:e0][:, None, None, :]).reshape(e0 - s0, na, -1)
            o += k
        X *= np.sqrt(w[s0:e0])[:, None, None]
        dsyrk(1., X.reshape(-1, tot), beta=1., c=G, trans=1, lower=0, overwrite_c=1)
    G = np.triu(G) + np.triu(G, 1).T
    E0 = data_map(h1, h2)
    nd = DATA * nl
    E, P = np.zeros((M, nd)), np.zeros(M)
    for a, (g, c) in enumerate(zip(grp, com)):
        E[off[a]:off[a + 1], DATA * c:DATA * (c + 1)] = E0[g]
        i, j = IDX[g].T
        P[off[a]:off[a + 1]] = (c1[c] * G4 * h1 ** 2 * (i <= SD) if g == RR else c2[c] * G4 * h2 ** 2 * (j <= SD) if g == QQ
                                else c1[c] * G3 * h2 ** 2 * (j <= SD - 1) + c2[c] * G3 * h1 ** 2 * (i <= SD - 1) if g == RQ
                                else -c1[c] + cv[c] * G3 * h1 ** 2 * (i <= SD - 1) if g == R else -c2[c] + cv[c] * G3 * h2 ** 2 * (j <= SD - 1) if g == Q else -cv[c])
    Lg = cholesky(G[:M, :M], lower=True)
    Y = solve_triangular(Lg, np.concatenate([E, G[:M, M:]], 1), lower=True)
    K = Y.T @ Y
    K[:nd, :nd] += (E * P[:, None]).T @ E
    K[nd:, nd:] -= G[M:, M:]
    o = nd
    for f, th in use:
        k = IN * f.shape[1]
        K[np.arange(o, o + k), np.arange(o, o + k)] += 1 / th
        o += k
    if use:                                               # minimum over the dual variables of the moments of phi
        try:
            cf = cho_factor(K[nd:, nd:])
        except np.linalg.LinAlgError:
            raise Failed('penalty of phi too large')
        X = K[nd:, :nd]
        K = K[:nd, :nd] - X.T @ cho_solve(cf, X)
    inside = np.concatenate([np.arange(DATA * c, DATA * c + IN) for c in range(nl)])
    rest = np.setdiff1d(np.arange(nd), inside)
    A = K[np.ix_(inside, inside)]
    X = K[np.ix_(inside, rest)]
    d = 1 / np.sqrt(abs(np.diag(A)))
    ev, U = np.linalg.eigh((A + A.T) / 2 * d * d[:, None])
    Z = U.T @ (d[:, None] * X)
    K = K[np.ix_(rest, rest)] - Z.T @ (Z / ev[:, None])
    info.update(neg=int((ev < 0).sum()), inner=ev.min())
    return (K + K.T) / 2, info
