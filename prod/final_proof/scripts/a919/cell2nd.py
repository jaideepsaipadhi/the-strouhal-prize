"""919, second program for condition (A), part 6: lower bound of the form on one cell for ALL fields.

Written from the text of 909 section 4 (Lemma 2); no code of the first program is used.  Ordinary floating point, Gauss sums.

On the cell [r0,r1] x [q0,q1] in (rho,theta), sides h1, h2:   int u^T C u >= data^T M data   for every psi in H^2, where the data are
  moments up to degree s inside, moments of psi and of its normal derivative up to degree s on the four sides, psi at the four corners.
"""
import numpy as np
from numpy.polynomial import legendre as Lg
from scipy.linalg import cho_factor, cho_solve, cholesky, solve_triangular
from scipy.linalg.blas import dsyrk
import point2
from point2 import RR, RQ, QQ, R, Q, V
from form2 import harmonic

SD = 3                                                    # degree s
GRP = [(SD + 2, SD), (SD + 1, SD + 1), (SD, SD + 2), (SD + 1, SD), (SD, SD + 1), (SD, SD)]          # degrees of the moments of the six parts of u
g2 = lambda q: 1 / (4. * (q + 1) * (q + 2))               # gamma_q^2


def leg(n, x, d=0):
    """Legendre polynomials 0..n (derivative d) at x: (len(x), n+1)"""
    return np.array([Lg.legval(x, Lg.legder(np.eye(n + 1)[j], d) if d else np.eye(n + 1)[j]) * np.ones(len(x)) for j in range(n + 1)]).T


def ortho(n, h, x, d=0):
    """orthonormal polynomials on an interval of length h at the points x of [-1,1]; d-th derivative in the true variable"""
    return leg(n, x, d) * np.sqrt((2 * np.arange(n + 1) + 1) / h) * (2 / h) ** d


def derivative_moments(n, h):
    """D1[i,l], D2[i,l]:  p_i' = sum_l D1[i,l] p_l ,  p_i'' = sum_l D2[i,l] p_l  (orthonormal polynomials)"""
    x, w = Lg.leggauss(n + 2)
    p = ortho(n, h, x)
    return [(ortho(n, h, x, d) * (w * h / 2)[:, None]).T @ p for d in (1, 2)]


def index(g):
    I, J = GRP[g]
    return [(i, j) for i in range(I + 1) for j in range(J + 1)]


# order of the data of one time component:  inside (s+1)^2 ; bottom psi, bottom psi_r ; top psi, top psi_r ; left psi, left psi_q ; right psi, right psi_q ; corners 00, 01, 10, 11 (rho end, theta end)
n1 = SD + 1
IN = n1 * n1
DATA = IN + 8 * n1 + 4


def data_map(h1, h2):
    """matrices E[g] (moments of the part g of u) x (data), by partial integration"""
    e = np.array([-1., 1.])
    a, b = ortho(SD + 2, h1, e), ortho(SD + 2, h2, e)     # values at the ends (end, degree)
    a1, b1 = ortho(SD + 2, h1, e, 1), ortho(SD + 2, h2, e, 1)
    A1, A2 = derivative_moments(SD + 2, h1)
    B1, B2 = derivative_moments(SD + 2, h2)
    ins = lambda i, j: i * n1 + j
    side = lambda s, normal, k: IN + (2 * s + normal) * n1 + k         # s = 0 bottom, 1 top, 2 left, 3 right
    corner = lambda p, q: IN + 8 * n1 + 2 * p + q
    out = []
    for g in range(6):
        E = np.zeros((len(index(g)), DATA))
        for m, (i, j) in enumerate(index(g)):
            if g == RR:                                   # int p_i q_j psi_rr = [p_i q_j psi_r] - [p_i' q_j psi] + int p_i'' q_j psi
                for t in (0, 1):
                    sg = 2 * t - 1
                    E[m, side(t, 1, j)] += sg * a[t, i]
                    E[m, side(t, 0, j)] -= sg * a1[t, i]
                for l in range(n1):
                    E[m, ins(l, j)] += A2[i, l]
                assert abs(A2[i, n1:]).max() < 1e-9 * (1 + abs(A2).max())
            elif g == QQ:
                for t in (0, 1):
                    sg = 2 * t - 1
                    E[m, side(2 + t, 1, i)] += sg * b[t, j]
                    E[m, side(2 + t, 0, i)] -= sg * b1[t, j]
                for l in range(n1):
                    E[m, ins(i, l)] += B2[j, l]
            elif g == RQ:                                 # corners - sides + inside
                for p in (0, 1):
                    for q in (0, 1):
                        E[m, corner(p, q)] += (2 * p - 1) * (2 * q - 1) * a[p, i] * b[q, j]
                for t in (0, 1):
                    sg = 2 * t - 1
                    for l in range(n1):
                        E[m, side(t, 0, l)] -= sg * a[t, i] * B1[j, l]
                        E[m, side(2 + t, 0, l)] -= sg * b[t, j] * A1[i, l]
                for l in range(n1):
                    for k in range(n1):
                        E[m, ins(l, k)] += A1[i, l] * B1[j, k]
            elif g == R:
                for t in (0, 1):
                    E[m, side(t, 0, j)] += (2 * t - 1) * a[t, i]
                for l in range(n1):
                    E[m, ins(l, j)] -= A1[i, l]
            elif g == Q:
                for t in (0, 1):
                    E[m, side(2 + t, 0, i)] += (2 * t - 1) * b[t, j]
                for l in range(n1):
                    E[m, ins(i, l)] -= B1[j, l]
            else:
                E[m, ins(i, j)] = 1.
        out.append(E)
    return out


def data_of(f, fr, fq, h1, h2):
    """data of a function given by callables of (xi, eta) in [-1,1]^2: values and derivatives with respect to rho and theta (test only)"""
    x, w = Lg.leggauss(40)
    p, q = ortho(SD, h1, x) * (w * h1 / 2)[:, None], ortho(SD, h2, x) * (w * h2 / 2)[:, None]
    o = [(p.T @ f(x[:, None], x[None]) @ q).ravel()]
    one = np.ones(1)
    for t in (-1., 1.):
        o += [(q.T @ g(t * one, x)) for g in (f, fr)]
    for t in (-1., 1.):
        o += [(p.T @ g(x, t * one)) for g in (f, fq)]
    o.append(np.array([f(a * one, b * one)[0] for a in (-1, 1) for b in (-1, 1)]))
    return np.concatenate(o)


class Failed(Exception):
    pass


def eliminate_high(C, LM, K1, Nc):
    """pointwise minimum over the harmonics above K1 (psi itself does not occur for them)"""
    n = len(C)
    lo, hi = np.arange(2 * K1 + 1), np.arange(2 * K1 + 1, Nc)
    nl = len(lo)
    Cl = C[:, :, lo][:, :, :, :, lo].reshape(n, 6 * nl, 6 * nl)
    nf = LM.shape[1] if LM is not None else 0
    Ll = np.zeros((n, nf, 6, nl))
    if nf:
        m = min(nl, LM.shape[2])
        Ll[:, :, RR, :m] = Ll[:, :, QQ, :m] = LM[:, :, :m]
    Ll = Ll.reshape(n, nf, 6 * nl)
    G = np.zeros((n, nf, nf))
    if len(hi) == 0:
        return Cl, Ll, G, 1.
    assert abs(C[:, V][:, hi]).max() == 0
    Ch = C[:, :5, :, :5][:, :, hi][:, :, :, :, hi].reshape(n, 5 * len(hi), -1)
    X = C[:, :5, :, :][:, :, hi][:, :, :, :, lo].reshape(n, 5 * len(hi), 6 * nl)
    Lh = np.zeros((n, nf, 5, len(hi)))
    if nf:
        for a, c in enumerate(hi):
            if c < LM.shape[2]:
                Lh[:, :, RR, a] = Lh[:, :, QQ, a] = LM[:, :, c]
    Lh = Lh.reshape(n, nf, 5 * len(hi))
    d = 1 / np.sqrt(np.einsum('qii->qi', Ch))
    w = np.linalg.eigvalsh(Ch * d[:, :, None] * d[:, None])[:, 0].min()
    if w <= 0:
        raise Failed('high harmonics not positive at a point: %.3g' % w)
    Y = np.linalg.solve(Ch, np.concatenate([X, np.swapaxes(Lh, 1, 2)], 2))
    YX, YL = Y[:, :, :6 * nl], Y[:, :, 6 * nl:]
    Cl = Cl - np.swapaxes(X, 1, 2) @ YX
    if nf:
        Ll = Ll - np.swapaxes(YL, 1, 2) @ X
        G = Lh @ YL
    return (Cl + np.swapaxes(Cl, 1, 2)) / 2, Ll, G, w


def cell_matrix(F, Fun, r0, r1, q0, q1, K1, KM, nq=8, ns=16, KPH=11, pfs=(.05, .0002, .0006, .002, .005, .01, .02), scan=(0., 1.15, 1.5, 2., 3., 5., 9.), check=False):
    """matrix M on (data x components, functionals), after elimination of the moments inside;   returns M and a dictionary with diagnostics"""
    cell = point2.Cell(F, r0, r1, q0, q1, nq=nq, ns=ns, Fun=Fun)
    C, phis = point2.matrix(cell, KM)
    h1, h2, w = cell.h1, cell.h2, cell.w
    n = len(w)
    nl = 2 * K1 + 1
    Cl, Ll, GF, wh = eliminate_high(C, cell.LM, K1, 2 * KM + 1)
    nf = Ll.shape[1]
    ix = lambda g, c: g * nl + c
    # penalties for phi  (only where eps or eps0 varies)
    Phi = []
    Pen = np.zeros_like(Cl)
    for ph, phr, phq, e in phis:
        if np.any(e[1]):
            kc = min(2 * KPH + 1, next(iter(ph.values())).shape[-2])
            full = []
            for X in (ph, phr, phq):
                Z = np.zeros((n, kc, 6 * nl))
                for g, m in X.items():
                    Z[:, :, g * nl:g * nl + m.shape[-1]] += np.broadcast_to(m, (n,) + m.shape[-2:])[:, :kc]
                full.append(Z)
            # price  (pf eps) |grad phi|^2  for the unit penalty pf
            unit = e[0].min() / (g2(SD) * max(h1, h2) ** 2)
            Phi.append((full[0], unit))
            Pen += unit * (np.swapaxes(full[0], 1, 2) @ full[0] - g2(SD) * (h1 ** 2 * np.swapaxes(full[1], 1, 2) @ full[1] + h2 ** 2 * np.swapaxes(full[2], 1, 2) @ full[2]))
    vary = [c for c in range(nl) if np.any(Cl[:, ix(V, c), ix(V, c)] != 0) or np.any(Pen[:, ix(V, c), ix(V, c)] != 0)]
    act = np.array([ix(g, c) for g in range(5) for c in range(nl)] + [ix(V, c) for c in vary])
    Ca, Pen = Cl[:, act][:, :, act], Pen[:, act][:, :, act]
    grp, com = act // nl, act % nl
    # penalties for psi_r, psi_q: chosen so that the smallest eigenvalue (in natural units) is as large as possible
    from form2 import nu, ETA, gam, Om, CH
    visc = (1 - ETA) * nu * np.exp(-2 * (r0 + r1) / 2)
    S = cell.S
    q = (cell.r ** -2.)[:, None]
    T = point2_time()
    hrr, hrq, hqq = [(q * f) @ T for f in (S[2, 0] - S[1, 0], S[1, 1] - S[0, 1], S[0, 2] + S[1, 0])]
    lam = np.sqrt(hrq ** 2 + ((hqq - hrr) / 2) ** 2).max() + 1e-3 * visc / (g2(SD) * max(h1, h2) ** 2)      # largest strain on the cell
    gk = np.array([gam(harmonic(c)) * harmonic(c) * Om * (1 - CH) for c in range(nl)])
    k = np.arange(nq) if nq <= 5 else np.array([0, 2, nq - 3, nq - 1])
    sub = (k[:, None] * nq + k).ravel()                   # points for the choice of the penalties; all points are checked at the end
    scale = np.where(grp < 3, visc ** -.5, np.where(grp < 5, (lam + gk[com]) ** -.5, 0))
    for a in np.where(grp == V)[0]:
        scale[a] = 1 / np.sqrt(np.max(Ca[:, a, a] + .05 * Pen[:, a, a]))

    def penal(t1, t2, tv):
        """diagonal of the change of C and the weights of the projected norms"""
        D = np.zeros(len(act))
        c1, c2 = np.maximum(t1 * lam - gk, .1 * t1 * lam), np.maximum(t2 * lam - gk, .1 * t2 * lam)
        cv = np.zeros(nl)
        cv[vary] = tv
        G4, G3 = g2(SD + 1), g2(SD)
        for a, (g, c) in enumerate(zip(grp, com)):
            D[a] = (-c1[c] * G4 * h1 ** 2 if g == RR else -c1[c] * G3 * h2 ** 2 - c2[c] * G3 * h1 ** 2 if g == RQ else -c2[c] * G4 * h2 ** 2 if g == QQ
                    else c1[c] - cv[c] * G3 * h1 ** 2 if g == R else c2[c] - cv[c] * G3 * h2 ** 2 if g == Q else cv[c])
        return D, (c1, c2, cv)
    tv = .02 * lam / (g2(SD) * max(h1, h2) ** 2) if vary else 0.
    dd = np.arange(len(act))

    def optimum(pf):
        """best factors t1, t2 of the penalties for psi_r, psi_q, if the penalty for phi is pf"""
        B0 = (Ca[sub] + pf * Pen[sub]) * scale[:, None] * scale

        def quality(t1, t2):
            D, _ = penal(t1, t2, tv)
            B = B0.copy()
            B[:, dd, dd] += D * scale ** 2
            return np.linalg.eigvalsh(B)[:, 0].min()
        best = max((quality(t, t), t, t) for t in scan)
        for _ in range(2):
            for f1, f2 in ((1.7, 1), (.6, 1), (1, 1.7), (1, .6)):
                t = (best[1] * f1, best[2] * f2)
                best = max(best, (quality(*t),) + t)
        return best
    # the penalties for psi_r, psi_q cost nothing for smooth fields; the one for phi costs the fraction pf of eps|grad phi|^2: take the smallest that is good enough
    ref = optimum(pfs[0] if Phi else 0.)
    pf, best = (pfs[0] if Phi else 0.), ref
    if Phi:
        for p in pfs[1:]:
            v = optimum(p)
            if v[0] > .6 * ref[0] and v[0] > 0:
                pf, best = p, v
                break
    if check:
        return best[0], dict(t1=best[1], t2=best[2], lam=lam, high=wh, pf=pf)
    if best[0] <= 0:
        raise Failed('cell too large: r = %.4g, theta = %.4g .. %.4g, smallest eigenvalue %.3g' % (np.exp(r0), q0, q1, best[0]))
    D, (c1, c2, cv) = penal(best[1], best[2], tv)
    Ca = Ca + pf * Pen
    Ca[:, dd, dd] += D
    Phi = [(f, pf * unit) for f, unit in Phi] if pf > 0 else []
    # Gram matrix of the moments (and of the functionals, and of the moments of phi)
    xi = cell.xi
    pr, pq_ = ortho(SD + 2, h1, xi), ortho(SD + 2, h2, xi)
    tab = [np.array([[pr[x, i] * pq_[y, j] for i, j in index(g)] for x in range(nq) for y in range(nq)]) for g in range(6)]
    nm = np.array([len(index(g)) for g in grp])
    off = np.r_[0, np.cumsum(nm)]
    M = off[-1]
    nph = sum(IN * f.shape[1] for f, _ in Phi)
    tot = M + nf + nph
    G = np.zeros((tot, tot), order='F')
    Lact = Ll[:, :, act]
    na = len(act)
    chunk = max(1, int(3e7 // (na * tot)))
    for s0 in range(0, n, chunk):
        rows = []
        for x in range(s0, min(n, s0 + chunk)):
            try:
                Li = solve_triangular(np.linalg.cholesky(Ca[x]), np.eye(na), lower=True)
            except np.linalg.LinAlgError:
                raise Failed('form not positive at a point: r = %.4g theta = %.4g' % (cell.r[x], cell.th[x]))
            B = np.zeros((na, tot))
            for g in range(6):
                a = np.where(grp == g)[0]
                if len(a):
                    B[:, off[a[0]]:off[a[-1] + 1]] = np.einsum('na,m->nam', Li[:, a], tab[g][x]).reshape(na, -1)
            B[:, M:M + nf] = Li @ Lact[x].T
            o = M + nf
            for f, _ in Phi:
                z = Li @ f[x][:, act].T
                B[:, o:o + z.shape[1] * IN] = np.einsum('nc,m->ncm', z, tab[V][x]).reshape(na, -1)
                o += z.shape[1] * IN
            rows.append(B * np.sqrt(w[x]))
        dsyrk(1., np.concatenate(rows), beta=1., c=G, trans=1, lower=0, overwrite_c=1)
    G = np.triu(G) + np.triu(G, 1).T
    # from moments to data
    E0 = data_map(h1, h2)
    E = np.zeros((M, DATA * nl))
    P = np.zeros(M)
    G4, G3 = g2(SD + 1), g2(SD)
    for a, (g, c) in enumerate(zip(grp, com)):
        E[off[a]:off[a + 1], DATA * c:DATA * (c + 1)] = E0[g]
        I = np.array(index(g))
        i, j = I[:, 0], I[:, 1]
        P[off[a]:off[a + 1]] = (c1[c] * G4 * h1 ** 2 * (i <= SD) if g == RR else c2[c] * G4 * h2 ** 2 * (j <= SD) if g == QQ
                                else c1[c] * G3 * h2 ** 2 * (j <= SD - 1) + c2[c] * G3 * h1 ** 2 * (i <= SD - 1) if g == RQ
                                else -c1[c] + cv[c] * G3 * h1 ** 2 * (i <= SD - 1) if g == R else -c2[c] + cv[c] * G3 * h2 ** 2 * (j <= SD - 1) if g == Q else -cv[c])
    Lg_ = cholesky(G[:M, :M], lower=True, overwrite_a=False)
    Y = solve_triangular(Lg_, np.concatenate([E, G[:M, M:]], 1), lower=True)
    nd = DATA * nl
    K = Y.T @ Y
    K[:nd, :nd] += (E * P[:, None]).T @ E
    K[nd:, nd:] -= G[M:, M:]
    K[nd:nd + nf, nd:nd + nf] -= np.einsum('q,qij->ij', w, GF)
    o = nd + nf
    for f, th in Phi:
        k = IN * f.shape[1]
        K[np.arange(o, o + k), np.arange(o, o + k)] += 1 / th
        o += k
    if nph:                                               # minimum over the dual variables of the moments of phi
        A = K[nd + nf:, nd + nf:]
        try:
            cf = cho_factor(A)
        except np.linalg.LinAlgError:
            raise Failed('penalty of phi too large')
        X = K[nd + nf:, :nd + nf]
        K = K[:nd + nf, :nd + nf] - X.T @ cho_solve(cf, X)
    inside = np.concatenate([np.arange(DATA * c, DATA * c + IN) for c in range(nl)])
    rest = np.setdiff1d(np.arange(nd + nf), inside)
    A = K[np.ix_(inside, inside)]
    X = K[np.ix_(inside, rest)]
    d = 1 / np.sqrt(abs(np.diag(A)))
    ev, U = np.linalg.eigh((A + A.T) / 2 * d * d[:, None])
    neg = int((ev < 0).sum())
    Z = U.T @ (d[:, None] * X)
    K = K[np.ix_(rest, rest)] - Z.T @ (Z / ev[:, None])
    return (K + K.T) / 2, dict(quality=best[0], pf=pf, t1=best[1], t2=best[2], lam=lam, high=wh, neg=neg, inner=abs(ev).min(),
                               price=(c1.max() * G4 * h1 ** 2 / visc, (c1.max() * h2 ** 2 + c2.max() * h1 ** 2) * G3 / visc / 2, c2.max() * G4 * h2 ** 2 / visc))


def point2_time(_c=[]):
    from form2 import timefunctions, KF
    if not _c:
        _c.append(timefunctions(KF, 48))
    return _c[0]


if __name__ == '__main__':
    # test 1: the data map for a smooth function
    rng = np.random.default_rng(0)
    h1, h2 = .3, .5
    a, b, c, d = rng.standard_normal(4) * 2
    f = lambda x, y: np.sin(a * x + b * y + .3) + np.cos(c * x - d * y)
    fr = lambda x, y: (a * np.cos(a * x + b * y + .3) - c * np.sin(c * x - d * y)) * 2 / h1
    fq = lambda x, y: (b * np.cos(a * x + b * y + .3) + d * np.sin(c * x - d * y)) * 2 / h2
    frr = lambda x, y: (-a * a * np.sin(a * x + b * y + .3) - c * c * np.cos(c * x - d * y)) * (2 / h1) ** 2
    fqq = lambda x, y: (-b * b * np.sin(a * x + b * y + .3) - d * d * np.cos(c * x - d * y)) * (2 / h2) ** 2
    frq = lambda x, y: (-a * b * np.sin(a * x + b * y + .3) + c * d * np.cos(c * x - d * y)) * 4 / h1 / h2
    x, w = Lg.leggauss(40)
    D = data_of(f, fr, fq, h1, h2)
    E = data_map(h1, h2)
    for g, u in enumerate((frr, frq, fqq, fr, fq, f)):
        p, q = ortho(SD + 2, h1, x) * (w * h1 / 2)[:, None], ortho(SD + 2, h2, x) * (w * h2 / 2)[:, None]
        m = p.T @ u(x[:, None], x[None]) @ q
        print('moments of part %d: error of the data map %.1e' % (g, max(abs(m[i, j] - e @ D) for (i, j), e in zip(index(g), E[g]))))
    # test 2: the four inequalities (I1), (I2), (I3) for random functions
    for q in (3, 4):
        worst = 0
        x, w = Lg.leggauss(60)
        for _ in range(200):
            co = rng.standard_normal(30) * np.exp(-rng.uniform(0, 1) * np.arange(30))
            p = leg(29, x)
            u, du = p @ co, leg(29, x, 1) @ co
            pr = lambda v, m: ((p[:, :m + 1] * w[:, None]).T @ v) * (np.arange(m + 1) + .5)
            u2 = u - p[:, :q + 1] @ pr(u, q)
            d2 = (w * du ** 2).sum() - (w * (p[:, :q] @ pr(du, q - 1)) ** 2).sum()
            worst = max(worst, (w * u2 ** 2).sum() / (4 * d2))
        print('degree %d: largest quotient %.5f, gamma^2 = %.5f' % (q, worst, g2(q)))
