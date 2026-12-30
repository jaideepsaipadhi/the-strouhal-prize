"""920, second program for the five forms M of 917 section 4, part 1: the flow and the weights at the points of a strip of cells.

Everything is computed from the definitions in the text of 917 (sections 4, 6, 7).  The weights W_*.npz of the first program are not used.
From 919 come the values of the stream functions (flow2, dual2.Solutions) and the constants (form2).

Cells: [r0, r1] in rho = ln r, angular intervals tk; nq x nq Gauss points in every cell.  Arrays have the shape (cell, point, ...)."""
import os, sys
import numpy as np
A919 = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'a919')
sys.path.insert(0, A919)
import flow2
from form2 import nu, Om, KF, C0, ETA, DEL, gam, tau, eps, eps0, harmonic, timefunctions, XS, RE0

R2 = 209999.
TJ = dict(near=dict(a1=1.4e6, b1=1e5, d1=500., A2=750., MX=4.8e7), boxa=dict(t1=800., t3=5.3, t8=2.3), boxb=dict(t2=4.9, t4=4.3, t5=.135, t6=.053, t7=9.),
          far=dict(t9=24700., t10=273., a=1.1e7, b=5.1e5, da=22., db=1.43))
SIGMA = dict(near=.7, boxa=.9, boxb=.9, far=.8)


# ---- the cut-off functions
def S5(t):
    """value, first and second derivative of the step t^3 (10 - 15 t + 6 t^2)"""
    t = np.clip(t, 0, 1)
    return t ** 3 * (10 - 15 * t + 6 * t * t), 30 * t * t * (1 - t) ** 2, 60 * t * (1 - t) * (1 - 2 * t)


def box(x, y, p=100., q=300., s=20., t=200.):
    """A, A', A'' (derivatives in x) and B, B', B'' (derivatives in y > 0);  zeta = 1 - A B"""
    f, f1, f2 = S5((abs(x) - p) / (q - p))
    A = 1 - f, -np.sign(x) * f1 / (q - p), -f2 / (q - p) ** 2
    L, yy = np.log(t / s), np.maximum(y, 1e-3 * s)
    g, g1, g2 = S5(np.log(yy / s) / L)
    B = 1 - g, -g1 / (L * yy), -(g2 / L ** 2 - g1 / L) / yy ** 2
    return A, B


def fall(r, R, ratio):
    """1 for r < R, 0 for r > ratio R;  and  r d/dr"""
    L = np.log(ratio)
    f, f1, _ = S5(np.log(r / R) / L)
    return 1 - f, -f1 / L


def quarter(r, R, ratio):
    """eta = cos(pi/2 S5(ln(r/R)/ln ratio)) and |eta'|"""
    L = np.log(ratio)
    f, f1, _ = S5(np.log(r / R) / L)
    return np.where(r >= ratio * R, 0., np.cos(np.pi / 2 * f)), np.pi / 2 * np.sin(np.pi / 2 * f) * f1 / (L * r)


# ---- flow at the Gauss points of a strip
_ID = {}


def nodes(nq, ns):
    if (nq, ns) not in _ID:
        gq, wq = flow2.gauss(nq)
        gs = flow2.gauss(ns)[0]
        _ID[nq, ns] = gq, wq, gs, flow2.interp_matrices(gs, gq, range(3))
    return _ID[nq, ns]


class Strip:
    """r, th, w (weights of the Gauss sum for drho dtheta), S[i,j]: derivatives d_rho^i d_theta^j of the stream function (without the uniform stream),
    G: the same with it, i + j <= 2;  last index: component in time"""

    def __init__(s, F, r0, r1, tk, nq=8, ns=16, KF_=KF, Sol=None):
        gq, wq, gs, ID = nodes(nq, ns)
        tk = np.asarray(tk, float)
        m = len(tk) - 1
        h, g = (r1 - r0) / 2, np.diff(tk) / 2
        s.r0, s.r1, s.tk, s.nq, s.m = r0, r1, tk, nq, m
        rs, rq = np.exp((r0 + r1) / 2 + h * gs), np.exp((r0 + r1) / 2 + h * gq)
        ths = ((tk[:-1] + tk[1:]) / 2)[:, None] + g[:, None] * gs
        thq = ((tk[:-1] + tk[1:]) / 2)[:, None] + g[:, None] * gq
        n = nq * nq
        s.r = np.broadcast_to(np.repeat(rq, nq), (m, n)).copy()
        s.th = np.tile(thq, (1, nq))
        s.w = h * g[:, None] * np.outer(wq, wq).ravel()
        s.gq = gq
        V = F.values(rs, ths.ravel())[:2 * KF_ + 1].reshape(-1, ns, m, ns)

        def der(V, i, j):
            """(component, ns, cell, ns) -> (cell, point, component)"""
            v = np.tensordot(np.tensordot(V, ID[i], (1, 1)), ID[j], (2, 1))          # component, cell, x, y
            v = v / h ** i / g[None, :, None, None] ** j
            return np.moveaxis(v.reshape(len(V), m, n), 0, 2)
        s.S = {(i, j): der(V, i, j) for i in range(3) for j in range(3 - i)}
        s.G = {k: v.copy() for k, v in s.S.items()}
        si, co = s.r * np.sin(s.th), s.r * np.cos(s.th)
        for (i, j), v in s.G.items():
            v[..., 0] += (si, co, -si)[j]
        s.E = [np.broadcast_to(np.repeat(ID[d] @ eps(rs) / h ** d, nq), (m, n)) for d in range(3)]          # eps, d_rho, d_rho^2
        s.E0 = [np.broadcast_to(np.repeat(ID[d] @ eps0(rs) / h ** d, nq), (m, n)) for d in range(3)]
        for e in (s.E, s.E0):
            if abs(e[1]).max() < 1e-10 * (1 + abs(e[0]).max()):
                e[1], e[2] = 0 * e[1], 0 * e[2]
        # Hessian of the stream function in the frame e_r, e_theta (the uniform stream has none)
        q = s.r[..., None] ** -2.
        S = s.S
        s.hrr, s.hrq, s.hqq = q * (S[2, 0] - S[1, 0]), q * (S[1, 1] - S[0, 1]), q * (S[0, 2] + S[1, 0])
        if Sol is not None:
            X = Sol.values(rs, ths.ravel()).reshape(-1, ns, m, ns)
            d1, d2 = [der(X, *o).reshape(m, n, 35, 23) for o in ((1, 0), (0, 1))]
            s.M = largest(d1, d2, s.r)

    # ---- quantities of the text
    def velocity(s):
        """u1 = U_1 - 1, u2 (steady part), d_y u1, and the means over a period A2^2 = |U~|^2, B2^2 = |grad U~|^2"""
        c, si, r = np.cos(s.th), np.sin(s.th), s.r
        S = s.S
        u1, u2 = (c * S[0, 1][..., 0] + si * S[1, 0][..., 0]) / r, (si * S[0, 1][..., 0] - c * S[1, 0][..., 0]) / r
        u1y = si ** 2 * s.hrr[..., 0] + 2 * si * c * s.hrq[..., 0] + c ** 2 * s.hqq[..., 0]
        A2 = (S[1, 0][..., 1:] ** 2 + S[0, 1][..., 1:] ** 2).sum(-1) / r ** 2
        B2 = (s.hrr[..., 1:] ** 2 + 2 * s.hrq[..., 1:] ** 2 + s.hqq[..., 1:] ** 2).sum(-1)
        return u1, u2, u1y, A2, B2

    def p(s, sigma):
        """the factor p of Lemma 5"""
        _, _, _, A2, B2 = s.velocity()
        q = sigma / (DEL * s.E[0] * (A2 / (ETA * nu) + B2 / C0) + 1e-300)
        return q / (1 + q)

    def strain_norms(s, nt=96):
        """S_* = max over time of |S|, and s_1 .. s_6: s_j = sum over l >= j of max over time of |S_l(t)|, S_l the harmonic l of the strain"""
        P, Q = s.hrq, (s.hqq - s.hrr) / 2                 # S_rr and S_r,theta
        T = timefunctions((P.shape[-1] - 1) // 2, nt)
        top = np.sqrt(((P @ T) ** 2 + (Q @ T) ** 2).max(-1))
        out = []
        for l in range(1, (P.shape[-1] - 1) // 2 + 1):
            c, d = slice(2 * l - 1, 2 * l), slice(2 * l, 2 * l + 1)
            a, b, e = [(P[..., i] * P[..., j] + Q[..., i] * Q[..., j])[..., 0] for i, j in ((c, c), (c, d), (d, d))]
            out.append(np.sqrt(np.maximum((a + e) + np.sqrt((a - e) ** 2 + 4 * b * b), 0)))          # 2 x largest eigenvalue: max over t of |sqrt2 (S_c cos + S_s sin)|^2
        out = np.array(out)
        return top, [out[j - 1:].sum(0) for j in range(1, 7)]


BETA = None


def largest(d1, d2, r, nt=96):
    """M(x) = max over |c| = 1 and t of |sum beta_i^(1/2) c_i x_i|^2  = max over t of the largest eigenvalue of the 2 x 2 matrix  sum beta_i x_i x_i^T"""
    global BETA
    if BETA is None:
        BETA = np.load(os.path.join(A919, '..', 'a909', 'beta916.npz'))['beta'][:35]
    T = timefunctions(11, nt)
    b = BETA[:, None]
    p = q = o = 0
    a, d = (d1 @ T), (d2 @ T)
    aa, dd, ad = (b * a * a).sum(-2), (b * d * d).sum(-2), (b * a * d).sum(-2)
    return ((aa + dd) / 2 + np.sqrt((aa - dd) ** 2 / 4 + ad ** 2)).max(-1) / r ** 2


# ---- weights of the steady groups:  sum q_j / t_j = int (a, b, chi) W (a, b, chi)^T dx
def weight_parts(s, group, K_in_t10=False):
    """dictionary  t_j name -> list of (row (a, b, chi) at the points, factor):  q_j = int sum factor (row . (a, b, chi))^2 dx"""
    r, x, y = s.r, s.r * np.cos(s.th), s.r * np.sin(s.th)
    u1, u2, u1y, A2, B2 = s.velocity()
    z = np.zeros_like(r)
    one = z + 1
    row = lambda a, b, c: np.stack([a + z, b + z, c + z], -1)
    if group == 'near':
        e, d = quarter(r, 250., 1.32)
        both = lambda f: [(row(1, 0, 0), f), (row(0, 1, 0), f)]
        return dict(a1=[(row(1, 0, 0), e ** 2)], b1=[(row(0, 1, 0), e ** 2)], d1=both(d ** 2), A2=both(A2), MX=both(s.M if hasattr(s, 'M') else z))
    (A, A1, AA), (B, B1, BB) = box(x, y)
    zeta = 1 - A * B
    K = fall(r, R2, 3.)[0]
    if group == 'boxa':
        return dict(t1=[(row(B, 0, B1), abs(A1))], t3=[(row(0, 1, 0), 4 * A * B1 ** 2)], t8=[(nu * row(-2 * A * B1, 2 * A1 * B, -(AA * B + A * BB)), one)])
    if group == 'boxb':
        gz = (A1 * B) ** 2 + (A * B1) ** 2
        hz = (AA * B) ** 2 + 2 * (A1 * B1) ** 2 + (A * BB) ** 2
        f = (u1 ** 2 + u2 ** 2) * (gz + 2 * y ** 2 * hz)
        return dict(t2=[(row(0, 1, 0), 18 * (A1 * B) ** 2), (row(0, 0, 1), 2 * (AA * B) ** 2)],          # (3|A'|B|b| + |A''|B|chi|)^2 <= 2 (..)^2 + 2 (..)^2
                    t4=[(row(0, 1, 0), A * y ** 2 * BB ** 2)], t5=[(row(0, 1, 0), (y * AA * B) ** 2)],
                    t6=[(row(1, 0, 0), f), (row(0, 1, 0), f)], t7=[(row(u2, u1, 0), 2 * K * zeta ** 2)])
    if group == 'far':
        e, d = quarter(r, 1400., 3.)
        return dict(t9=[(row(u1, -u2, 0), 4 * K * zeta ** 2)], t10=[(row(1, 0, 0), 4 * zeta ** 2 * u1y ** 2 * (K if K_in_t10 else 1))],
                    a=[(row(1, 0, 0), e ** 2)], b=[(row(0, 1, 0), e ** 2)], da=[(row(1, 0, 0), d ** 2)], db=[(row(0, 1, 0), d ** 2)])


def weights(s, group, T=None):
    """W (cell, point, 3, 3) of  sum q_j / t_j"""
    T = T or TJ[group]
    W = 0
    for k, L in weight_parts(s, group).items():
        for v, f in L:
            W = W + (f / T[k])[..., None, None] * v[..., :, None] * v[..., None, :]
    return W
