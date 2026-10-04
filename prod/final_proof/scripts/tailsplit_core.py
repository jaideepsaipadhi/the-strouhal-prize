"""97 (tail split): per-psi-mode 1-D machinery for ALTERNATIVE tail complements of the core J.
Same basis/bookkeeping as 80 (qf_oblique): C^2 quintic-Hermite nodal fns + (1-s^2)^3 Jacobi bubbles,
wall psi''(1) fn, psi=psi'=psi''=0 at r=100.  Forms per mode m (exact 1-D splits, 61 P4):
  a    = ||Delta u||^2 = int (|(L f)'|^2 + m^2/r^2 |L f|^2) r dr        (level-2 energy; Leray P ignored, as 80 S6)
  b2_e = ||grad u||_e^2 = ||D^2 psi||_e^2                               (element-local, 71's LHS)
  b0_e = ||u||_e^2 = ||grad psi||_e^2
  b1   = <grad u, grad v> = sum_e b2_e                                   (the i k Omega term of 91's pairing)
Tails (rich space V = J + T_B truncated at bubble degree p_e+Lt):
  'B'    : T_B, hierarchical bubble/nodal complement (80)
  'perp' : a-orthogonal complement of J in V   (energy / H^2-orthogonal; 62's original T)
  'hyb'  : T_B, with every T_B fn touching an element adjacent to an M-jump node a-orthogonalised
           against the J fns touching those elements (local orthogonalisation, 'mortar patch')
  ('stokes', k, Omega, nu): {u : nu a(u,y) + i k Omega b1(u,y) = 0 for all y in J}   (91 sec 3.4)
Quantities (all per mode m):
  sin2(J,T) = sigma_min((I-P_J)Q_T)^2 in the a-norm
  S2 = sup_T sum_e w2_e b2_e / a,  w2_e = target_e^2    (<= 1 <=> weighted level-2 target met; 71 G_sym form)
  S0 = sup_T sum_e w0_e b0_e / a,  w0_e = target_e^4    (<= 1 <=> G_full (level-0 vs level-2) target met)
  sct(k) = sup_{t in T, y in J} |<(ikOm + nu A)t, A y>| / (||At|| ||Ay||)       (91's sigma_ct, A-pairing ~ a)
Truncation in Lt: sups over T subset of the true T are LOWER bounds on the true sup; sin2 over a truncated T is
an UPPER bound for 'B'.  Convergence Lt 16 -> 24 is reported.  Float, INDICATIVE."""
import numpy as np
from numpy.polynomial import legendre as L
from scipy.special import eval_jacobi
from scipy.linalg import solve_triangular, qr
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from a2_angle import hermite_node_polys

NQ = 120
xq, wq = L.leggauss(NQ)
HN = hermite_node_polys()
_bub = {}
def bub(n):
    if n not in _bub:
        x = np.cos(np.pi*(np.arange(n+7)+0.5)/(n+7))
        c = L.legfit(x, (1-x**2)**3*eval_jacobi(n, 3, 3, x), n+6)
        _bub[n] = c/np.max(np.abs(c))
    return _bub[n]
_val = {}
def vals(key, c):
    if key not in _val:
        _val[key] = [L.legval(xq, L.legder(c, j) if j else c) for j in range(4)]
    return _val[key]

def tgt(r_mid):   # 71 / a6 zone targets
    return 175.30 if r_mid < 1.5 else 36.01 if r_mid < 4 else 17.64 if r_mid < 28 else 6.03
CP_TAB = [(8, 1.3991), (12, 1.1475), (16, 1.0686), (24, 1.0114), (32, 0.9906), (48, 0.9759), (64, 0.9716)]
def CP(p):
    c = CP_TAB[0][1]
    for pt, cp in CP_TAB:
        if p >= pt: c = cp
    return c
def Lam_r(p, h): return p/(CP(p)*h)

def elem_rows(key, c, a, b, m, sc):
    """rows (a, b2, b0) at quadrature nodes of element [a,b] for a fn with Legendre coeffs c (times sc)."""
    h = (b-a)/2; r = (a+b)/2 + h*xq
    P = vals(key, c); f0, f1, f2, f3 = sc*P[0], sc*P[1]/h, sc*P[2]/h**2, sc*P[3]/h**3
    Lp = f2 + f1/r - m*m*f0/r**2
    dLp = f3 + f2/r - f1/r**2 - m*m*f1/r**2 + 2*m*m*f0/r**3
    sw = np.sqrt(wq*r*h)
    ra = np.concatenate([dLp*sw, (m/r)*Lp*sw])
    rb2 = np.concatenate([f2*sw, np.sqrt(2)*m*(f1/r - f0/r**2)*sw, (f1/r - m*m*f0/r**2)*sw])
    rb0 = np.concatenate([f1*sw, (m/r)*f0*sw])
    return ra, rb2, rb0

class Mode:
    """basis of the rich space V for one mode m on layout (edges, P, M); J by rule."""
    def __init__(self, edges, P, M, m, Lt=16, rule="max"):
        self.edges = edges; els = list(zip(edges[:-1], edges[1:])); self.els = els
        ne = len(els); self.ne = ne; self.m = m
        cols = []          # list of (pieces {e: (key, c, sc)}, inJ, touch set)
        for e in range(ne):
            p = P[e]; nJ = max(p-5, 0) if m <= M[e] else 0
            for n in range(0, max(p-5, 0)+Lt):
                cols.append(({e: (('b', n), bub(n), 1.0)}, n < nJ, {e}))
        self.jump_nodes = []
        for i in range(1, ne):
            hl = (els[i-1][1]-els[i-1][0])/2; hr = (els[i][1]-els[i][0])/2
            if M[i-1] != M[i] and min(M[i-1], M[i]) < m <= max(M[i-1], M[i]):
                self.jump_nodes.append(i)
            inJ = m <= (max(M[i-1], M[i]) if rule == "max" else min(M[i-1], M[i]))
            for j in range(3):
                cols.append(({i-1: (('h', 1, j), HN[(1, j)], hl**j), i: (('h', 0, j), HN[(0, j)], hr**j)}, inJ, {i-1, i}))
        h0 = (els[0][1]-els[0][0])/2
        cols.append(({0: (('h', 0, 2), HN[(0, 2)], h0**2)}, m <= M[0], {0}))
        nr_a = 2*NQ
        nc = len(cols)
        Ra = np.zeros((ne*nr_a, nc)); B2 = [[] for _ in range(ne)]; B0 = [[] for _ in range(ne)]
        idx = [[] for _ in range(ne)]
        for j, (pcs, _, _) in enumerate(cols):
            for e, (key, c, sc) in pcs.items():
                ra, rb2, rb0 = elem_rows(key, c, *els[e], m, sc)
                Ra[e*nr_a:(e+1)*nr_a, j] = ra; B2[e].append(rb2); B0[e].append(rb0); idx[e].append(j)
        nrm = np.linalg.norm(Ra, axis=0); Ra /= nrm; self.nrm = nrm
        self.idx = [np.array(i) for i in idx]
        self.B2 = [np.array(B2[e]).T/nrm[self.idx[e]] for e in range(ne)]
        self.B0 = [np.array(B0[e]).T/nrm[self.idx[e]] for e in range(ne)]
        self.inJ = np.array([c[1] for c in cols]); self.touch = [c[2] for c in cols]
        Q, R = np.linalg.qr(Ra)
        d = np.abs(np.diag(R))
        assert d.min() > 1e-13*d.max(), "rich space rank-deficient in a: %g" % (d.min()/d.max())
        self.R = R; self.nc = nc
        self.YJ = R[:, self.inJ]
        self.QJ = orth(self.YJ)

    def _elem(self, NT, which):
        """per-element row blocks of the tail basis NT (given in y = R c coords)"""
        Z = solve_triangular(self.R, NT)
        Bs = self.B2 if which == "b2" else self.B0
        return [Bs[e] @ Z[self.idx[e]] for e in range(self.ne)]

    def G1y(self):
        """b1 Gram in y coords: R^-T (sum_e B2_e^T B2_e) R^-1"""
        nc = self.nc; G = np.zeros((nc, nc))
        for e in range(self.ne):
            i = self.idx[e]; G[np.ix_(i, i)] += self.B2[e].T @ self.B2[e]
        X = solve_triangular(self.R, G, trans='T')
        return solve_triangular(self.R, X.T, trans='T').T

    def tail_basis(self, kind):
        R = self.R; nc = self.nc
        if kind == "B":
            return orth(R[:, ~self.inJ])
        if kind == "perp":
            Qf, _ = np.linalg.qr(self.YJ, mode="complete")
            return Qf[:, self.QJ.shape[1]:]
        if kind == "perpP":
            # a_P-orthogonal complement, a_P = ||P Delta u||^2 = a - m coth(m ln 100) |psi''(1)|^2 (Leray correction:
            # only the wall psi''(1) function has Delta psi(1) != 0; derivation in 97 sec 1.3)
            m = self.m; jw = nc-1                      # wall function is the last column
            c = 0.0 if m == 0 else m/np.tanh(m*np.log(100.0))
            ew = np.zeros(nc); ew[jw] = 1.0/self.nrm[jw]
            wv = solve_triangular(R, ew, trans='T')    # psi''(1) as a functional in y coords
            GP = np.eye(nc) - c*np.outer(wv, wv)
            self.lamP = np.linalg.eigvalsh(GP).min()
            C = GP @ self.YJ
            Qf, _ = np.linalg.qr(C, mode="complete")
            return Qf[:, C.shape[1]:]
        if kind == "hyb":
            patch = set()
            for i in self.jump_nodes: patch |= {i-1, i}
            TB = R[:, ~self.inJ].copy()
            if patch:
                jp = [j for j in range(nc) if self.inJ[j] and self.touch[j] & patch]
                tt = [t for t, j in enumerate(np.where(~self.inJ)[0]) if self.touch[j] & patch]
                if jp:
                    Qp = orth(R[:, jp])
                    TB[:, tt] -= Qp @ (Qp.T @ TB[:, tt])
            return orth(TB)
        if kind[0] == "stokes":
            _, k, Om, nu = kind
            G = nu*np.eye(nc) + 1j*k*Om*self.G1y()
            C = G.conj().T @ self.YJ          # T_k = {y_u : C^H y_u = 0}
            Qf, _ = np.linalg.qr(C, mode="complete")
            return Qf[:, C.shape[1]:]
        raise ValueError(kind)

    def sin2(self, NT):
        Rb = NT - self.QJ @ (self.QJ.conj().T @ NT)
        return np.linalg.svd(Rb, compute_uv=False)[-1]**2

    def sup(self, NT, w, which="b2", blocks=None):
        Bl = blocks if blocks is not None else self._elem(NT, which)
        M = np.concatenate([np.sqrt(w[e])*Bl[e] for e in range(self.ne)])
        return np.linalg.svd(M, compute_uv=False)[0]**2

    def sup_local(self, NT, which="b2", blocks=None):
        """per-element sup_T b_e / a  -> effective Lambda_e = 1/sqrt(.) (b2) or 1/(.)^(1/4) (b0)"""
        Bl = blocks if blocks is not None else self._elem(NT, which)
        return np.array([np.linalg.norm(b, 2)**2 for b in Bl])

    def sigma_ct(self, NT, k, Om, nu):
        nc = self.nc
        G = nu*np.eye(nc) + 1j*k*Om*self.G1y()
        return np.linalg.svd(self.QJ.conj().T @ G @ NT, compute_uv=False)[0]

def orth(A):
    Q, R = np.linalg.qr(A)
    d = np.abs(np.diag(R))
    return Q[:, d > 1e-12*d.max()] if len(d) else Q

def weights(edges):
    t = [tgt((a+b)/2) for a, b in zip(edges[:-1], edges[1:])]
    return np.array(t)**2, np.array(t)**4

def ring_M(edges):
    return [int(np.ceil(b*tgt((a+b)/2) - 1e-9)) for a, b in zip(edges[:-1], edges[1:])]

# ---- layouts ----
E71 = [1, 1.5, 2.5, 4] + list(range(12, 101, 8))
P71 = [48, 24, 32, 69, 69, 69] + [32]*9
E80 = [1.0, 1.1447, 1.3104, 1.5, 1.8251, 2.2206, 2.7019, 3.2875, 4.0, 4.8593, 5.9031, 7.1712, 8.7116, 10.583,
       12.856, 15.618, 18.973, 23.049, 28.0, 34.117, 41.571, 49.571, 57.571, 65.571, 73.571, 81.571, 89.571, 94.786, 100.0]
P80 = [44]*3 + [64]*17 + [57, 48, 42, 37, 33, 30, 19, 18]
def p_target(edges, pmin=8):
    """least p with Lam_r(61 C_P) >= zone target (no mu rule)"""
    out = []
    for a, b in zip(edges[:-1], edges[1:]):
        h = (b-a)/2; t = tgt((a+b)/2); p = pmin
        while Lam_r(p, h) < t: p += 1
        out.append(p)
    return out
def ndof(P, M):
    """per-harmonic core dof ~ sum_e p_e (2 M_e + 1) (80's convention)"""
    return sum(p*(2*Me+1) for p, Me in zip(P, M))
