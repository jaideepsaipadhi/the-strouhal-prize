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
import os as _os
_ENR_RMAX = float(_os.environ.get('GAL_ENRICH_RMAX', 'inf'))   # v97: enrich only elements with b <= RMAX
_KMINW = float(_os.environ.get('GAL_ENRICH_KMINW', '0'))
_SG = int(_os.environ.get('GAL_ENRICH_SG', '0'))   # v97: stable-GFEM interpolant degree (0 = off, else >= 6)       # v97: per-k slot activity (0 = off)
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

# v91: default cap on enrichment bubbles per element (ENRICH_SPEC 'v91 changes' (b)); None = all
ENRICH_NB_DEFAULT = 0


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
            # v91 (ENRICH_SPEC "v91 changes"): PARTITION-OF-UNITY enrichment with a GLOBAL phase.  Enrichment functions
            # = g_k(r) * N(r), g_k = exp(i kappa_k (r - r0)), r0 = r_e (a constant phase anchor), N = EVERY local shape
            # function of an enriched element: the bubbles B_n (per element) and the C^2 vertex functions N_{i,q} at
            # vertices i INTERIOR to the enriched region (both adjacent elements enriched; shared -> C^2).  Region
            # boundary vertices (inner r_e vertex, vertex to the unenriched edge/lift element) and the trace node are
            # NOT enriched, so trace dofs / inner continuity are untouched.
            r_e, minw = float(enrich[0]), float(enrich[2])
            # v91 (b): nb = max enrichment bubbles per element (None = all p_e-5).  The high bubbles times the phase are
            # nearly in the polynomial span (Gram cond 1e14-1e16, near-singular Newton Jacobian); capping them is the
            # stable option (cond ~1e9-1e12, accuracy still 1e3-1e6x better than polynomial-only).
            nb = enrich[3] if len(enrich) > 3 else ENRICH_NB_DEFAULT
            self.enr_nb = None if nb is None else int(nb)
            kap = {int(k): complex(v) for k, v in enrich[1].items()}
            assert 1 in kap and all(k >= 1 for k in kap), "kap_dict needs keys k>=1 incl. 1"
            self.kap = kap
            self.enrich = (r_e, dict(kap), minw)
            self.enr_r0 = r_e
            k1 = kap[1]
            self.qextra = np.zeros(E, int)
            kmax = max(abs(v) for v in kap.values())
            for e in range(E):
                a, b = self.elems[e]
                # width rule uses |Re kappa_1| (v91 (c): street harmonics have Re kappa < 0 in the e^{ik tau} convention)
                _kw = (max(abs(v.real) for v in kap.values()), _KMINW) if _KMINW else (abs(k1.real), minw)   # v97
                if (a < r_e - 1e-12 or self.h[e] * _kw[0] / (2 * np.pi) < _kw[1] or e == self.lift_elem
                        or e == E - 1 or self.p[e] < 6 or b > _ENR_RMAX + 1e-12):
                    continue
                self.enr_elems.append(e)
                self.qextra[e] = int(np.ceil(1.5 * kmax * self.h[e] + 1e-9)) + 4
            es = set(self.enr_elems)
            self.enr_local = {e: [] for e in self.enr_elems}   # e -> [(j, ('B', n) | ('H', xi-coeffs))]
            self.enrich_vidx = {}
            self.enrich_ridx = {}                              # boundary RAMP slots (i, q) -> j
            for e in self.enr_elems:
                i = e                                            # left vertex of e; interior iff e-1 enriched
                if e - 1 in es:
                    for q in range(3):
                        self.enrich_vidx[(i, q)] = j
                        for ee, sd in ((e - 1, 1), (e, 0)):
                            fac = (self.h[ee] / 2) ** q / hn[i] ** q
                            cf = _HC[:, 3 * sd + q] * fac
                            self.enr_local[ee].append((j, ('H', cf)))
                            self._pieces[ee].append((j, ('X', 'H', cf)))
                        self._elem_of.append(e)
                        j += 1
                else:                                            # region boundary vertex: ramp (g - T2_i g) N_{i,q} on e
                    j = self._add_ramp(e, i, 0, hn, j)
                for n in range(self.p[e] - 5 if self.enr_nb is None else min(self.p[e] - 5, self.enr_nb)):
                    self.enrich_idx[(e, n)] = j
                    self.enr_local[e].append((j, ('B', n)))
                    self._pieces[e].append((j, ('X', 'B', n)))
                    self._elem_of.append(e)
                    j += 1
                if e + 1 not in es:                              # right region boundary (edge/lift side): ramp
                    j = self._add_ramp(e, e + 1, 1, hn, j)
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

    def node_index(self, r, tol=1e-9):
        """index i with |nodes[i] - r| <= tol (ZONE P4); ValueError if none."""
        d = np.abs(np.asarray(self.nodes) - float(r))
        i = int(np.argmin(d))
        if d[i] > tol:
            raise ValueError("r=%r is not a node (nearest %r, tol %g)" % (r, self.nodes[i], tol))
        return i

    def support(self, j):
        """(a, b): closed radial interval containing supp phi_j = union of elements carrying a piece of j (ZONE P4)."""
        sup = getattr(self, "_support_cache", None)
        if sup is None:
            lo = np.full(self.n, np.inf); hi = np.full(self.n, -np.inf)
            for e, pcs in enumerate(self._pieces):
                a, b = self.elems[e]
                for pc in pcs:
                    jj = pc[0]
                    lo[jj] = min(lo[jj], a); hi[jj] = max(hi[jj], b)
            sup = self._support_cache = (lo, hi)
        return float(sup[0][j]), float(sup[1][j])

    def elem_of(self, j):
        """element index owning dof j (vertex dofs: the element to the right of the node, last elem for r=100)."""
        return self._elem_of[j]

    def _locate(self, r):
        edges = np.array(self.nodes)
        e = np.clip(np.searchsorted(edges, r, side="right") - 1, 0, len(self.elems) - 1)
        return e

    def _add_ramp(self, e, i, sd, hn, j):
        """v91 boundary ramp at region-boundary vertex i (side sd of element e): slots (g_k - T2_i[g_k]) N_{i,q}|_e,
        T2_i = 2nd-order Taylor polynomial of g_k at r_i  ->  vanishes with 2 derivatives at r_i (and N_{i,q} at the
        other node): C^2, supported on e only, vertex/trace dofs and the unenriched neighbour untouched."""
        ri = self.nodes[i]
        for q in range(3):
            fac = (self.h[e] / 2) ** q / hn[i] ** q
            cf = _HC[:, 3 * sd + q] * fac
            self.enrich_ridx[(i, q)] = j
            self.enr_local[e].append((j, ('R', cf, ri)))
            self._pieces[e].append((j, ('X', 'R', cf, ri)))
            self._elem_of.append(e)
            j += 1
        return j

    def kinact(self, k):
        """v97: enrichment slots INACTIVE at harmonic k >= 1 (frozenset of j). A slot is active at k iff every element
        it lives on has width >= GAL_ENRICH_KMINW wavelengths of Re kappa_k.  Unset env => empty (pre-v97 behaviour)."""
        if not getattr(self, 'n_enr', 0) or not _KMINW:
            return frozenset()
        cache = self.__dict__.setdefault('_kinact', {})
        k = int(k)
        if k not in cache:
            kap = self.kappa(k); bad = set()
            elems_of = {}
            for e, lst in self.enr_local.items():
                for j, _ in lst:
                    elems_of.setdefault(j, []).append(e)
            for j, es in elems_of.items():
                if min(self.h[e] for e in es) * abs(kap.real) / (2 * np.pi) < _KMINW:
                    bad.add(j)
            cache[k] = frozenset(bad)
        return cache[k]

    def kappa(self, k):
        """kappa_k for k >= 1 (default k*kappa_1, s1); None if no v90 enrichment."""
        if not self._enr_v90:
            return None
        k = int(k)
        return self.kap[k] if k in self.kap else k * self.kap[1]

    def eval(self, r, d=0, k=None):
        """(nr, n) d-th r-derivatives.  k=None: real array, v90 enrichment columns 0 (legacy behaviour).
        k given (v91): complex array; columns enr_slice = exp(i kappa_k (r - r0)) * N (PU, global phase) incl. chain rule;
        k=0 -> enrichment columns 0; k<0 -> conj(eval(r, d, -k))."""
        r = np.atleast_1d(np.asarray(r, float))
        assert 0 <= d <= 4
        if k is not None and int(k) < 0:
            return np.conj(self.eval(r, d, -int(k)))
        out = np.zeros((len(r), self.n)) if k is None else np.zeros((len(r), self.n), complex)
        kap = self.kappa(k) if (k is not None and int(k) > 0) else None
        _ina = self.kinact(k) if kap is not None else frozenset()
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
                    out[m, j] = self._enr_piece(c[1:], r[m], a, b, d, kap)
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
        if _ina:
            out[:, sorted(_ina)] = 0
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
            for j, spec in self.enr_local[e]:
                Nd = self._loc_derivs(spec, r[m], a, b, d)
                for k in range(1, K + 1):
                    out[k, m, j] = 0 if j in self.kinact(k) else self._enr_combine(Nd, r[m], d, self.kappa(k), spec, (a, b))
        return out

    # ---- v91 PU enrichment helpers: on element e, slot j is exp(i kappa (r - r0)) * L(xi), L = bubble or Hermite piece
    @staticmethod
    def _loc_derivs(spec, r, a, b, d):
        """[d^q/dr^q L(xi(r)) * comb(d, q) for q = 0..d] (q-th r-derivative of the local shape function)."""
        from math import comb
        xi = (2 * r - a - b) / (b - a)
        s2 = 2.0 / (b - a)
        if spec[0] == 'B':
            return [_bubble(spec[1], xi, q) * s2 ** q * comb(d, q) for q in range(d + 1)]
        cf = spec[1]                                          # 'H' and 'R' (Hermite piece)
        return [P.polyval(xi, P.polyder(cf, q) if q else cf) * s2 ** q * comb(d, q) for q in range(d + 1)]

    def _sg_poly(self, a, b, kap):
        """v97 stable enrichment: monomial coeffs (in t = (r-a)/h) of the degree-q interpolant I_q[g] of
        g = exp(i kap (r - r0)) on [a, b] matching g, g', g'' at both ends + Chebyshev interior points."""
        key = (round(a, 12), round(b, 12), complex(kap))
        cache = self.__dict__.setdefault('_sgc', {})
        if key in cache:
            return cache[key]
        from math import factorial
        q = _SG; h = b - a; n = q + 1
        rows, rhs = [], []
        for t0 in (0.0, 1.0):
            g0 = np.exp(1j * kap * (a + t0 * h - self.enr_r0))
            for m in range(3):
                rows.append([factorial(p) / factorial(p - m) * t0 ** (p - m) if p >= m else 0.0 for p in range(n)])
                rhs.append(g0 * (1j * kap * h) ** m)
        ni = n - 6
        ti = 0.5 - 0.5 * np.cos(np.pi * (np.arange(ni) + 1) / (ni + 1))
        for t0 in ti:
            rows.append([t0 ** p for p in range(n)]); rhs.append(np.exp(1j * kap * (a + t0 * h - self.enr_r0)))
        cf = np.linalg.solve(np.array(rows, float), np.array(rhs, complex))
        cache[key] = cf
        return cf

    def _phase_derivs(self, spec, r, d, kap, ab=None):
        """[G^{(m)}(r), m = 0..d]: G = g = exp(i kappa (r - r0)), or for a ramp ('R', cf, ri) G = g - T2_ri[g].
        v97 (GAL_ENRICH_SG = q >= 6, element ab given): G = g - I_q[g] (stable GFEM; vanishes to 2nd order at nodes)."""
        from math import factorial
        g = np.exp(1j * kap * (r - self.enr_r0))
        out = [g * (1j * kap) ** m for m in range(d + 1)]
        if _SG and ab is not None and spec[0] != 'R':
            a, b = ab; h = b - a; cf = self._sg_poly(a, b, kap); t = (r - a) / h
            for m in range(d + 1):
                out[m] = out[m] - P.polyval(t, P.polyder(cf, m) if m else cf) / h ** m
            return out
        if spec[0] == 'R':
            ri = spec[2]
            gi = np.exp(1j * kap * (ri - self.enr_r0))
            t = r - ri
            for m in range(min(d, 2) + 1):
                out[m] = out[m] - gi * sum((1j * kap) ** s_ * t ** (s_ - m) / factorial(s_ - m) for s_ in range(m, 3))
        return out

    def _enr_combine(self, Nd, r, d, kap, spec=('B',), ab=None):
        G = self._phase_derivs(spec, r, d, kap, ab)
        return sum(Nd[q] * G[d - q] for q in range(d + 1))

    def _enr_piece(self, spec, r, a, b, d, kap):
        return self._enr_combine(self._loc_derivs(spec, r, a, b, d), r, d, kap, spec, (a, b))

    def eval_coeffs(self, c, r, d=0, k=None):
        return self.eval(r, d, k) @ c

    def quad(self, npts_per_elem=None):
        """Gauss-Legendre per element; exact for polynomials in r of degree <= 2*npts-1.
        default npts = max(p)+3 (exact for r^a phi_i phi_j with a<=5 ... any d1,d2).
        v90 (ENRICH_SPEC s3, P2): enriched elements (self.enr_elems) use gal_oscquad.nodes -> exact (to qerr_bound)
        for poly(2p+6) e^{i w xi}, w = 1.5 max|kappa_k| h_e; never fewer points than the default rule."""
        n = npts_per_elem or (self.deg + 3)
        x, w = np.polynomial.legendre.leggauss(n)
        enr = getattr(self, "enr_elems", None)
        kmax = None
        if enr is not None and len(enr) and isinstance(self.enrich, tuple) and isinstance(self.enrich[1], dict):
            import gal_oscquad
            kmax = max(abs(complex(k)) for k in self.enrich[1].values())
            enr = set(int(e) for e in enr)
        rq, wq = [], []
        for e, (a, b) in enumerate(self.elems):
            if kmax is not None and e in enr:                    # v90 enrichment
                xe, we = gal_oscquad.nodes(e, a, b, self.p[e], kmax, D=max(2 * self.p[e] + 6, 2 * n - 1), nmin=n)
                if not hasattr(self, "qrec"):
                    self.qrec = {}
                self.qrec[e] = gal_oscquad._REC[e]                # v91: per-basis record (P10 enrich_qerr)
            elif self.qextra is not None and self.qextra[e]:     # v89 legacy: enriched element -> more points
                xe, we = np.polynomial.legendre.leggauss(n + int(self.qextra[e]))
            else:
                xe, we = x, w
            rq.append((a + b) / 2 + (b - a) / 2 * xe)
            wq.append((b - a) / 2 * we)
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

    def project(self, f, dfs=None, npts_per_elem=None, k=None, rcond=None, stable=False):
        """L2(r dr)-projection of callable f onto span (incl. trace dofs); returns coeffs.
        v91: k>=1 (or <0) -> projection onto poly + PU enrichment of harmonic k (complex), by weighted least squares
        (the Gram matrix is near singular, cond ~1e17: poly bubbles of degree ~kappa h nearly span g*N).
        stable=True: truncated SVD least squares with rcond (default 1e-13) -> drops near-dependent combinations
        (minimum-norm coefficients); the structural remedy is minw (elements narrower than minw wavelengths are not
        enriched, e.g. w=0.7).  k None/0 -> enrichment coefficients 0 (poly-only normal equations)."""
        rq, wq = self.quad(npts_per_elem)
        V = self.eval(rq, 0, k)
        fv = f(rq)
        act = np.ones(self.n, bool)
        if self.n_enr and (k is None or int(k) == 0):
            act[self.enr_slice] = False
        if self.n_enr and act.all():
            sw = np.sqrt(wq * rq)
            A = V * sw[:, None]
            if stable:
                cs = np.linalg.norm(A, axis=0); cs[cs == 0] = 1
                c = np.linalg.lstsq(A / cs, sw * fv, rcond=1e-13 if rcond is None else rcond)[0]
                return c / cs
            return np.linalg.lstsq(A, sw * fv, rcond=rcond)[0]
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
