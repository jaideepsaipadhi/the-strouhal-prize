"""gal_basis.py -- C^2 piecewise-polynomial radial basis on [1, 100] (see API.md).

Construction (per element [a,b], xi in [-1,1], r = (a+b)/2 + h xi/2, h=b-a):
  * vertex functions: quintic Hermite shapes H_{s,q}(xi), s in {left,right},
    q in {0,1,2}: d^q'/dr^q' H_{s,q} (node s) = delta_{q q'}, scaled by h^q so
    all vertex functions are O(1) (conditioning).  Global vertex function at
    node x_i with order q = union of the two adjacent element pieces -> C^2.
  * bubbles: B_n(xi) = (1-xi^2)^3 * Phat_n(xi), Phat_n = Jacobi P_n^{(3,3)}
    normalised in L2((1-xi^2)^3); n = 0..p-6.  Vanish with 2 derivatives at
    both endpoints -> C^2 trivially.  Requires p >= 5.
  * BCs: node r=1 order q=0,1 removed (psi = psi_r = 0 built in); q=2 kept.
  * trace dofs: node r=b_last orders 0,1,2 -> .trace_idx (scaled: coefficient
    c of trace dof q equals h_last^{-q} * d^q psi/dr^q(R); use .trace_scale).
"""
import numpy as np
import scipy.sparse as sp
from numpy.polynomial import polynomial as P
from scipy.special import eval_jacobi, gammaln

# quintic Hermite on [-1,1]: coefficients (monomial in xi) with
# d^q/dxi^q at xi=-1 (s=0) / xi=+1 (s=1) equal to delta (in xi-derivatives)
def _hermite_xi():
    A = np.zeros((6, 6))
    for s, x in enumerate((-1.0, 1.0)):
        for q in range(3):
            row = np.zeros(6)
            for k in range(q, 6):
                row[k] = np.prod(range(k - q + 1, k + 1)) * x ** (k - q)
            A[3 * s + q] = row
    C = np.linalg.solve(A, np.eye(6))  # column (3s+q) = coeffs of H_{s,q}
    return C

_HC = _hermite_xi()


_W = P.polypow([1.0, 0.0, -1.0], 3)


def _dP(n, k, x):
    """k-th derivative of normalised P_n^{(3,3)}."""
    if k > n:
        return np.zeros_like(x)
    lognorm = (7 * np.log(2) - np.log(2 * n + 7) + 2 * gammaln(n + 4)
               - gammaln(n + 7) - gammaln(n + 1))
    lf = gammaln(n + 7 + k) - gammaln(n + 7) - k * np.log(2)
    return np.exp(lf - 0.5 * lognorm) * eval_jacobi(n - k, 3 + k, 3 + k, x)


def _bubble(n, x, d):
    """d-th xi-derivative of (1-xi^2)^3 Phat_n(xi) (Leibniz)."""
    from math import comb
    out = np.zeros_like(x)
    for k in range(d + 1):
        wk = P.polyder(_W, d - k) if d - k else _W
        out += comb(d, k) * P.polyval(x, wk) * _dP(n, k, x)
    return out


class RadialBasis:
    def __init__(self, elems, p, lift_delta=None, lift_p=5, node_scale="auto", enrich=None):
        """lift_delta: if given, append/declare the thin lift element [R-delta, R] (66 s4.2):
        if the last element is wider than delta it is split at R-delta; the lift element gets
        degree lift_p (default 5 = no bubbles) and owns the r=R trace dofs.
        node_scale: 'min' (old rule), 'max', or 'auto' (= min unless adjacent h differ by >4x,
        then max, so no C^2 vertex fn blows up like (h_big/h_thin)^q on the wide neighbour)."""
        elems = [(float(a), float(b)) for a, b in elems]
        p = [int(p)] * len(elems) if np.isscalar(p) else [int(q) for q in p]
        self.lift_elem = None
        self.delta = None
        if lift_delta is not None:
            d = float(lift_delta)
            a, b = elems[-1]
            assert 0 < d <= b - a + 1e-14, "lift element wider than last element"
            if b - a - d > 1e-12:
                elems[-1] = (a, b - d); elems.append((b - d, b)); p.append(int(lift_p))
            else:
                p[-1] = int(lift_p)
            self.lift_elem = len(elems) - 1
            self.delta = d
        self.elems = [(float(a), float(b)) for a, b in elems]
        E = len(self.elems)
        for i in range(E - 1):
            assert abs(self.elems[i][1] - self.elems[i + 1][0]) < 1e-14, "elements must be contiguous"
        self.p = [int(p)] * E if np.isscalar(p) else [int(q) for q in p]
        assert len(self.p) == E and min(self.p) >= 5, "need p>=5 per element"
        self.nodes = [self.elems[0][0]] + [b for _, b in self.elems]
        self.h = np.array([b - a for a, b in self.elems])
        # node scale: use min adjacent h so both pieces stay O(1)
        nN = E + 1
        hn = np.empty(nN)
        for i in range(nN):
            adj = [self.h[e] for e in (i - 1, i) if 0 <= e < E]
            rule = node_scale
            if rule == "auto":
                rule = "max" if max(adj) > 4 * min(adj) else "min"
            hn[i] = max(adj) if rule == "max" else min(adj)
        self.hnode = hn
        # dof table
        self._pieces = [[] for _ in range(E)]  # per elem: list of (j, coeffs_in_xi)
        self._elem_of = []
        j = 0
        self.vertex_idx = {}
        trace = []
        for i in range(nN):
            for q in range(3):
                if i == 0 and q < 2:
                    continue
                self.vertex_idx[(i, q)] = j
                for e, s in ((i - 1, 1), (i, 0)):
                    if 0 <= e < E:
                        # r-derivative dof -> xi-derivative: d/dr = (2/h) d/dxi
                        fac = (self.h[e] / 2) ** q / hn[i] ** q
                        self._pieces[e].append((j, _HC[:, 3 * s + q] * fac))
                self._elem_of.append(min(i, E - 1) if i < E else E - 1)
                if i == nN - 1:
                    trace.append(j)
                j += 1
        self.bubble_idx = {}
        for e in range(E):
            for n in range(self.p[e] - 5):
                self.bubble_idx[(e, n)] = j
                self._pieces[e].append((j, ('B', n)))
                self._elem_of.append(e)
                j += 1
        # v89 radial wave enrichment (ENRICH.md): on elements with a >= r_e and width >= minw wavelengths of kappa_q,
        # extra dofs Re/Im[ e^{i kappa_q (r - a)} B_n(xi) ] (B_n = the element's bubbles) -> vanish with 2 derivatives at
        # both nodes (C^2, vertex/trace dofs untouched).  REAL functions, k-independent: with complex coefficients they
        # span e^{+i kappa r} B and e^{-i conj(kappa) r} B for every harmonic (reality + P_S automatic).  Appended
        # AFTER all existing dofs, so every non-enriched index is unchanged.
        self.enrich = None
        self.enrich_idx = {}
        self.qextra = None
        # v90 (ENRICH_SPEC s1-2): enrich=(r_e, {k: kappa_k}, minw) -> complex k-dependent W_{k,e,n}; index space uniform in k
        self.n_poly = j
        self.n_enr = 0
        self.enr_slice = slice(j, j)
        self.enr_elems = []
        self.kap = {}
        self._enr_v90 = enrich is not None and isinstance(enrich[1], dict)
        if self._enr_v90:
            r_e, minw = float(enrich[0]), float(enrich[2])
            kap = {int(k): complex(v) for k, v in enrich[1].items()}
            assert 1 in kap and all(k >= 1 for k in kap), "kap_dict needs keys k>=1 incl. 1"
            self.kap = kap
            self.enrich = (r_e, dict(kap), minw)
            k1 = kap[1]
            self.qextra = np.zeros(E, int)
            kmax = max(abs(v) for v in kap.values())
            for e in range(E):
                a, b = self.elems[e]
                if (a < r_e - 1e-12 or self.h[e] * k1.real / (2 * np.pi) < minw or e == self.lift_elem
                        or e == E - 1 or self.p[e] < 6):
                    continue
                self.enr_elems.append(e)
                for n in range(self.p[e] - 5):
                    self.enrich_idx[(e, n)] = j
                    self._pieces[e].append((j, ('X', n)))
                    self._elem_of.append(e)
                    j += 1
                # interim quad hint for the frozen quad body (P2 replaces quad): xi-frequency 1.5 kmax h
                self.qextra[e] = int(np.ceil(1.5 * kmax * self.h[e] + 1e-9)) + 4
            self.n_enr = j - self.n_poly
            self.enr_slice = slice(self.n_poly, j)
            self.dof_elem = np.array(self._elem_of)
        elif enrich is not None:   # legacy v89 tuple-list form (frozen)
            r_e, kaps, minw = float(enrich[0]), [complex(k) for k in enrich[1]], float(enrich[2])
            self.enrich = (r_e, tuple(kaps), minw)
            self.qextra = np.zeros(E, int)
            kmax = max(abs(k) for k in kaps)
            for e in range(E):
                a, b = self.elems[e]
                if a < r_e - 1e-12 or e == self.lift_elem or self.p[e] < 6:
                    continue
                hit = False
                for q, kap in enumerate(kaps):
                    if self.h[e] * abs(kap.real) / (2 * np.pi) < minw:
                        continue          # conditioning: short elements (< minw wavelengths) not enriched
                    hit = True
                    for n in range(self.p[e] - 5):
                        for part in (0, 1):
                            self.enrich_idx[(e, n, q, part)] = j
                            self._pieces[e].append((j, ('W', n, q, part)))
                            self._elem_of.append(e)
                            j += 1
                if hit:   # oscillatory products up to 3 kappa_max (test x quadratic term): xi-frequency w = 3 kmax h / 2
                    self.qextra[e] = int(np.ceil(1.5 * kmax * self.h[e] + 1e-9)) + 4
            self.dof_elem = np.array(self._elem_of)
        self.n = j
        self.trace_idx = np.array(trace)
        self.trace_scale = hn[-1] ** np.arange(3)  # c_q = psi^(q)(R) * hnode^q
        self.interior_idx = np.setdiff1d(np.arange(self.n), self.trace_idx)
        self.deg = max(self.p)
        # lift dofs (66 s4.2): exactly the node-E vertex fns; supported in the lift element
        self.lift_idx = self.trace_idx.copy() if self.lift_elem is not None else np.array([], int)

    @classmethod
    def from_layout(cls, name="doc80", delta=1.0 / 128, lift_p=5, scale=1.0, dyadic=10):
        """Named layouts.  'doc80': 80_QF_OBLIQUE s3.4, 28 geometric elements (p per table,
        M = 603 global), nodes rounded to multiples of 2^-dyadic (65 element maps; None = as printed),
        then the lift element [100-delta, 100] split off element 28 (+1 element, 29 total).
        scale in (0,1]: p_e -> max(5, round(scale*p_e)) (scaled-down version for tests).
        'doc80_small': same nodes, scale=0.125 (p 5..8), for fast tests."""
        if name == "doc80_small":
            name, scale = "doc80", 0.125
        if name != "doc80":
            raise ValueError(name)
        nodes = np.array(_DOC80_NODES)
        if dyadic is not None:
            nodes[1:-1] = np.round(nodes[1:-1] * 2 ** dyadic) / 2 ** dyadic
        p = [max(5, int(round(scale * q))) for q in _DOC80_P]
        return cls(list(zip(nodes[:-1], nodes[1:])), p, lift_delta=delta, lift_p=lift_p)

    def elem_of(self, j):
        """element index owning dof j (vertex dofs: the element to the right of the node, last elem for r=100)."""
        return self._elem_of[j]

    def _locate(self, r):
        edges = np.array(self.nodes)
        e = np.clip(np.searchsorted(edges, r, side="right") - 1, 0, len(self.elems) - 1)
        return e

    def kappa(self, k):
        """kappa_k for k >= 1 (default k*kappa_1, s1); None if no v90 enrichment."""
        if not self._enr_v90:
            return None
        k = int(k)
        return self.kap[k] if k in self.kap else k * self.kap[1]

    def eval(self, r, d=0, k=None):
        """(nr, n) d-th r-derivatives.  k=None: real array, v90 enrichment columns 0 (legacy behaviour).
        k given (v90): complex array; columns enr_slice = W_{k,e,n} incl. chain rule of e^{i kappa_k (r-a)};
        k=0 -> enrichment columns 0; k<0 -> conj(eval(r, d, -k))."""
        r = np.atleast_1d(np.asarray(r, float))
        assert 0 <= d <= 4
        if k is not None and int(k) < 0:
            return np.conj(self.eval(r, d, -int(k)))
        out = np.zeros((len(r), self.n)) if k is None else np.zeros((len(r), self.n), complex)
        kap = self.kappa(k) if (k is not None and int(k) > 0) else None
        e_of = self._locate(r)
        for e in np.unique(e_of):
            m = e_of == e
            a, b = self.elems[e]
            xi = (2 * r[m] - a - b) / (b - a)
            s = (2.0 / (b - a)) ** d
            bc = {}
            for j, c in self._pieces[e]:
                if isinstance(c, tuple) and c[0] == 'X':
                    if kap is None:
                        continue
                    from math import comb
                    n_ = c[1]
                    f = np.zeros(len(xi), complex)
                    for q in range(d + 1):
                        f += comb(d, q) * _bubble(n_, xi, d - q) * (2.0 / (b - a)) ** (d - q) * (1j * kap) ** q
                    out[m, j] = f * np.exp(1j * kap * (r[m] - a))
                elif isinstance(c, tuple) and c[0] == 'W':
                    n_, q_, part = c[1], c[2], c[3]
                    if (n_, q_) not in bc:
                        from math import comb
                        kq = self.enrich[1][q_]
                        g = np.exp(1j * kq * (r[m] - a))
                        f = np.zeros(len(xi), complex)
                        for kk in range(d + 1):
                            f += comb(d, kk) * _bubble(n_, xi, d - kk) * (2.0 / (b - a)) ** (d - kk) * (1j * kq) ** kk
                        bc[(n_, q_)] = f * g
                    out[m, j] = bc[(n_, q_)].imag if part else bc[(n_, q_)].real
                elif isinstance(c, tuple):
                    out[m, j] = _bubble(c[1], xi, d) * s
                else:
                    out[m, j] = P.polyval(xi, P.polyder(c, d) if d else c) * s
        return out

    def eval_all(self, r, d=0, K=None):
        """(K+1, nr, n) complex: eval(r, d, k) for k = 0..K (K default max key of kap_dict; k=0 enr cols 0).
        Polynomial columns and bubble xi-derivatives are computed once and shared across k."""
        from math import comb
        r = np.atleast_1d(np.asarray(r, float))
        K = (max(self.kap) if self.kap else 0) if K is None else int(K)
        base = self.eval(r, d)
        out = np.empty((K + 1,) + base.shape, complex)
        out[:] = base
        if not self.n_enr or K < 1:
            return out
        e_of = self._locate(r)
        for e in self.enr_elems:
            m = np.nonzero(e_of == e)[0]
            if not len(m):
                continue
            a, b = self.elems[e]
            xi = (2 * r[m] - a - b) / (b - a)
            s2 = 2.0 / (b - a)
            for n_ in range(self.p[e] - 5):
                j = self.enrich_idx[(e, n_)]
                Bd = [_bubble(n_, xi, d - q) * s2 ** (d - q) * comb(d, q) for q in range(d + 1)]
                for k in range(1, K + 1):
                    kap = self.kappa(k)
                    f = sum(Bd[q] * (1j * kap) ** q for q in range(d + 1))
                    out[k, m, j] = f * np.exp(1j * kap * (r[m] - a))
        return out

    def eval_coeffs(self, c, r, d=0, k=None):
        return self.eval(r, d, k) @ c

    def quad(self, npts_per_elem=None):
        """Gauss-Legendre per element; exact for polynomials in r of degree <= 2*npts-1.
        default npts = max(p)+3 (exact for r^a phi_i phi_j with a<=5 ... any d1,d2)."""
        n = npts_per_elem or (self.deg + 3)
        x, w = np.polynomial.legendre.leggauss(n)
        rq, wq = [], []
        for e, (a, b) in enumerate(self.elems):
            if self.qextra is not None and self.qextra[e]:      # v89: enriched element -> more points (oscillatory)
                x, w = np.polynomial.legendre.leggauss(n + int(self.qextra[e]))
            else:
                x, w = np.polynomial.legendre.leggauss(n) if self.qextra is not None else (x, w)
            rq.append((a + b) / 2 + (b - a) / 2 * x)
            wq.append((b - a) / 2 * w)
        return np.concatenate(rq), np.concatenate(wq)

    def stiff(self, ops, npts_per_elem=None):
        """ops: iterable of (a,d1,d2) -> dict {(a,d1,d2): csr  M_ij = int_1^R r^a phi_i^(d1) phi_j^(d2) dr}.
        Exact when a is a nonnegative integer and default npts (deg 2p+a <= 2(p+3)-1 => a<=5);
        negative a: quadrature approximation (r>=1, smooth, converges spectrally)."""
        rq, wq = self.quad(npts_per_elem)
        ops = list(ops)
        ds = sorted({d for _, d1, d2 in ops for d in (d1, d2)})
        V = {d: sp.csr_matrix(self.eval(rq, d)) for d in ds}
        res = {}
        for a, d1, d2 in ops:
            W = sp.diags(wq * rq ** a)
            res[(a, d1, d2)] = (V[d1].T @ W @ V[d2]).tocsr()
            res[(a, d1, d2)].eliminate_zeros()
        return res

    def mass(self, a=1, npts_per_elem=None):
        return self.stiff([(a, 0, 0)], npts_per_elem)[(a, 0, 0)]

    def project(self, f, dfs=None, npts_per_elem=None, k=None):
        """L2(r dr)-projection of callable f onto span (incl. trace dofs); returns coeffs.
        v90: k>=1 (or <0) -> Hermitian projection onto poly + W_{k,.} (complex); k None/0 -> enrichment
        coefficients 0 (projection onto the polynomial dofs only)."""
        rq, wq = self.quad(npts_per_elem)
        V = self.eval(rq, 0, k)
        fv = f(rq)
        act = np.ones(self.n, bool)
        if self.n_enr and (k is None or int(k) == 0):
            act[self.enr_slice] = False
        if self.n_enr and act.all():   # v90 enriched: Gram ~ cond(V)^2 (poly bubbles of degree ~kappa h nearly resolve W)
            sw = np.sqrt(wq * rq)          # -> least squares on the weighted collocation matrix (QR-quality)
            return np.linalg.lstsq(V * sw[:, None], sw * fv, rcond=None)[0]
        if act.all():
            M = V.conj().T @ (V * (wq * rq)[:, None])
            return np.linalg.solve(M, V.conj().T @ (wq * rq * fv))
        Va = V[:, act]
        M = Va.conj().T @ (Va * (wq * rq)[:, None])
        ca = np.linalg.solve(M, Va.conj().T @ (wq * rq * fv))
        out = np.zeros(self.n, ca.dtype)
        out[act] = ca
        return out

    def gram_cond(self, a=1, d=0):
        M = self.stiff([(a, d, d)])[(a, d, d)].toarray()
        return np.linalg.cond(M)


_DOC80_NODES = [1.0, 1.1447, 1.3104, 1.5, 1.8251, 2.2206, 2.7019, 3.2875, 4.0, 4.8593, 5.9031,
                7.1712, 8.7116, 10.583, 12.856, 15.618, 18.973, 23.049, 28.0, 34.117, 41.571,
                49.571, 57.571, 65.571, 73.571, 81.571, 89.571, 94.786, 100.0]
_DOC80_P = [44, 44, 44] + [64] * 17 + [57, 48, 42, 37, 33, 30, 19, 18]
DOC80_M = 603  # global angular cutoff, every element (80 s2.3/s3.4; M_w=263 withdrawn)


def uniform_geometric(n_elems=12, R=100.0, ratio=None):
    """helper mesh: geometric grading toward r=1 (boundary layer)."""
    ratio = ratio or (R - 1) ** (1.0 / n_elems)
    if abs(ratio - 1) < 1e-12:
        x = np.linspace(1, R, n_elems + 1)
    else:
        x = 1 + (R - 1) * (ratio ** np.arange(n_elems + 1) - 1) / (ratio ** n_elems - 1)
    x[0], x[-1] = 1.0, float(R)  # exact endpoints (the lift element's xi-map needs r=R exactly)
    return list(zip(x[:-1], x[1:]))
DOC80_P_MAX = max(_DOC80_P)                                         # 64: 'p' reported for size 'doc80,M,K'
DOC80_P_SMALL_MAX = max(max(5, int(round(0.125 * q))) for q in _DOC80_P)   # 8: 'doc80_small'
