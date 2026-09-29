"""89 (3): rigorous lower bound for the viscous Schur-coercivity factor of 62/80 on 80 §3.4's 28-element layout:

    s*(m) := inf_{t in T_B, t != 0}  inf_{j in J}  a_m(t - j) / a_m(t),      a_m(psi) = ||Delta u||^2 for u = curl(psi e^{im theta})
           = int r [ (L psi)_r^2 + (m/r)^2 (L psi)^2 ] dr,  L = d_rr + d_r/r - m^2/r^2      (= 80's sin^2, per psi-mode m)

J (global, M = 603 on every element): the C^2 quintic-Hermite nodal functions (3 per interior node; psi'' at r = 1;
none at r = 100) plus the bubbles of degree <= p_e.  T_B = (+)_e bubbles of degree > p_e (61 §1), i.e. psi = A^3 g on
element e, g in span{P_k : k >= p_e - 2}.  For |m| > 603 J has no mode-m content, so s* = 1 there.

Certificate (per m, at a trial s):  Q_s(x) := a(x) - s a(x_T) >= 0 for all x = j + t  <=>  s <= s*(m).
  * element-local variables: J-bubbles, T_L = A^3 P_k (p-2 <= k < K'), T_H = the rest (k >= K');
  * T_H: a(t_H) >= alpha ||g_H||^2 (Legendre level-1 chain, 61 §3.2), cross a(t_H, v) = -h^-4 <g_H, Ã^3(u L_u^3 v)>
    with the band part computed and the rest bounded (Chebyshev tail of u^-k), Schur-eliminated;
  * Gram matrices: Gauss-Legendre quadrature in arb, exact for the polynomial integrands obtained after replacing u^-k
    (u = r/h = rho + s) by its Chebyshev interpolant of degree D (sup error <= 4 R^-D/(R-1), ATAP Thm 8.2, |f| <= 1 on E_R);
    the replacement error is added entrywise (Cauchy-Schwarz with the exactly-integrated derivative norms);
  * interior elimination per element: y = Z^T w - X n (Z = float inverse Cholesky, X = float solve; exact congruence),
    Gershgorin lower bound on Z K_II Z^T, residual term F^T F / lambda subtracted -> rigorous nodal Schur S_e;
  * global nodal matrix sum_e S_e: PD by float-Cholesky congruence + arb Gershgorin (61 §3.3).
Floats are used ONLY as preconditioners/choices (X, Z, trial s); every inequality is checked in arb.

Usage:  python3 p1_gamma_sigma.py [--m 0,151,302,452,603] [--range A:B[:step]] [--slice i/n] [--out FILE] [--D 40]
Output: one json line per m: {m, s_float, s_cert, certified, ...}."""
import sys, json, time, argparse, math
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import numpy as np
from flint import arb, arb_mat, fmpq, fmpq_mat, fmpq_poly, ctx
import scipy.linalg as sla
from p1_layout28 import EDGES, P80, q as qrat
ctx.prec = 256
MGLOB = 603
ETA = fmpq(1, 10**6)

# ---------------- symbolic structure ----------------
# a(v,w) = h^-4 int [ u F_v F_w + mu u^-1 H_v H_w ] ds,  F = v''' + v''/u - (1+mu) v'/u^2 + 2 mu v/u^3,  H = v'' + v'/u - mu v/u^2
F_TERMS = [(3, 0, (1, 0)), (2, -1, (1, 0)), (1, -2, (-1, -1)), (0, -3, (0, 2))]   # (deriv, u-power, (c0, c1): c0 + c1 mu)
H_TERMS = [(2, 0, (1, 0)), (1, -1, (1, 0)), (0, -2, (0, -1))]
def gram_terms():
    T = {}
    def add(a, b, e, poly):   # poly: list of coefficients in mu
        k = (a, b, e); cur = T.get(k, [0, 0, 0, 0])
        for i, c in enumerate(poly): cur[i] += c
        T[k] = cur
    for a, ea, (x0, x1) in F_TERMS:
        for b, eb, (y0, y1) in F_TERMS:
            add(a, b, ea + eb + 1, [x0*y0, x0*y1 + x1*y0, x1*y1])
    for a, ea, (x0, x1) in H_TERMS:
        for b, eb, (y0, y1) in H_TERMS:
            add(a, b, ea + eb - 1, [0, x0*y0, x0*y1 + x1*y0, x1*y1])
    return {k: v for k, v in T.items() if any(v)}
# u L_u^3 v  (sympy, see 89 §3.2):  list of (mu power, deriv a, u power e, coeff)
ULLL = [(3, 0, -5, -1), (2, 2, -3, 3), (2, 1, -4, -9), (2, 0, -5, 20), (1, 4, -1, -3), (1, 3, -2, 6), (1, 2, -3, -21),
        (1, 1, -4, 45), (1, 0, -5, -64), (0, 6, 1, 1), (0, 5, 0, 3), (0, 4, -1, -3), (0, 3, -2, 6), (0, 2, -3, -9), (0, 1, -4, 9)]

# ---------------- quadrature / Legendre tables (cached by size) ----------------
_GL, _LEG = {}, {}
def gauss(nq):
    if nq not in _GL:
        xs, ws = [], []
        for k in range(nq):
            x, w = arb.legendre_p_root(nq, k, weight=True); xs.append(x); ws.append(w)
        _GL[nq] = (xs, ws)
    return _GL[nq]
def leg_table(nq, N, kmax):
    """Pd[k] = arb_mat nq x (N+1) of P_n^{(k)}(x_q), k = 0..kmax."""
    key = (nq, N, kmax)
    if key not in _LEG:
        xs, _ = gauss(nq)
        tab = [[[arb(0)]*(N+1) for _ in range(nq)] for _ in range(kmax+1)]
        for qi, x in enumerate(xs):
            for k in range(kmax+1):
                row = tab[k][qi]
                if k == 0: row[0] = arb(1)
                if N >= 1: row[1] = x if k == 0 else (arb(1) if k == 1 else arb(0))
                for n in range(1, N):
                    t = (2*n+1)*(x*row[n] + (k*tab[k-1][qi][n] if k else 0)) - n*row[n-1]
                    row[n+1] = t/(n+1)
        _LEG[key] = [arb_mat(t) for t in tab]
    return _LEG[key]

def cheb_interp_vals(rho, e, D, xs):
    """values at xs of the degree-D Chebyshev (2nd kind points) interpolant of (rho+s)^e, and its sup error bound."""
    n = D
    pts = [arb.pi()*j/n for j in range(n+1)]; X = [p.cos() for p in pts]
    fv = [(rho + x)**e for x in X]
    c = []
    for k in range(n+1):
        s = arb(0)
        for j in range(n+1):
            w = arb(1)/2 if j in (0, n) else arb(1)
            s += w*fv[j]*(k*pts[j]).cos()
        s = s*2/n
        if k in (0, n): s = s/2
        c.append(s)
    out = []
    for x in xs:   # Clenshaw
        b1 = b2 = arb(0)
        for k in range(n, 0, -1):
            b1, b2 = 2*x*b1 - b2 + c[k], b1
        out.append(x*b1 - b2 + c[0])
    semi = rho - 1                                   # |rho+z| >= 1 on E_R  => M = 1
    R = semi + (semi*semi - 1).sqrt()
    err = 4*R**(-n)/(R - 1)
    return out, err

# ---------------- exact basis ----------------
def A_apply(c):
    """Legendre coeffs of the antiderivative from -1 (61's A)."""
    out = [fmpq(0)]*(len(c)+1)
    for j, x in enumerate(c):
        if x == 0: continue
        if j == 0:
            out[0] += x; out[1] += x
        else:
            out[j+1] += x/(2*j+1); out[j-1] -= x/(2*j+1)
    return out
def leg_of_poly(pc):   # exact Legendre coefficients of a small polynomial (fmpq_poly)
    n = pc.degree(); out = []
    for k in range(n+1):
        P = fmpq_poly.legendre_p(k)
        prod = (pc*P).integral()
        out.append(fmpq(2*k+1, 2)*(prod(fmpq(1)) - prod(fmpq(-1))))
    return out
def hermite_leg(side, j, h):
    """quintic on [-1,1]: s-derivative j equal to h^j (r-derivative 1) at the node (side 0: s=-1, 1: s=+1), others 0."""
    rows, rhs = [], []
    for sd, s0 in ((0, -1), (1, 1)):
        for d in range(3):
            rows.append([fmpq(0) if k < d else fmpq(math.perm(k, d))*fmpq(s0)**(k-d) for k in range(6)])
            rhs.append(fmpq(h)**j if (sd == side and d == j) else fmpq(0))
    sol = fmpq_mat(rows).solve(fmpq_mat(6, 1, rhs))
    return leg_of_poly(fmpq_poly([sol[k, 0] for k in range(6)]))

class Element:
    def __init__(self, idx, D=40, Kp=None):
        a, b = qrat(EDGES[idx]), qrat(EDGES[idx+1]); p = P80[idx]
        self.idx, self.p = idx, p
        h = (b - a)/2; rho = (a + b)/(b - a); self.h_q, self.rho_q = h, rho
        self.h, self.rho = arb(h), arb(rho)
        self.Kp = Kp or (2*p + 24); Kp = self.Kp
        N = Kp + 2                                   # max polynomial degree in the basis
        self.D = D; nq = Kp + D + 6; self.nq = nq
        basis = []
        for side in (0, 1):
            for j in range(3): basis.append(hermite_leg(side, j, h))
        self.nJb = p - 5
        for k in list(range(3, p - 2)) + list(range(p - 2, Kp)):
            c = [fmpq(0)]*(k+1); c[k] = fmpq(1); basis.append(A_apply(A_apply(A_apply(c))))
        self.nb = len(basis); self.nT = Kp - (p - 2)
        C = fmpq_mat(N+1, self.nb, [basis[i][n] if n < len(basis[i]) else fmpq(0) for n in range(N+1) for i in range(self.nb)])
        Ca = arb_mat(C)
        xs, ws = gauss(nq); self.xs = xs
        Pd = leg_table(nq, N, 6)
        V = [Pd[k]*Ca*(self.h**0) for k in range(7)]                # nq x nb, s-derivatives
        # weighted u-powers at nodes
        upow = {}; uerr = {}
        for e in (1, 0):
            upow[e] = [(self.rho + x)**e for x in xs]; uerr[e] = arb(0)
        for e in range(-1, -6, -1):
            upow[e], uerr[e] = cheb_interp_vals(self.rho, e, D, xs)
        self.uerr = uerr
        Vl = [[[V[k][qq, i] for i in range(self.nb)] for qq in range(nq)] for k in range(7)]
        _wv = {}
        def WV(e, k):   # diag(w * u^e) V_k, by row scaling
            if (e, k) not in _wv:
                _wv[(e, k)] = arb_mat([[ws[qq]*upow[e][qq]*x for x in Vl[k][qq]] for qq in range(nq)])
            return _wv[(e, k)]
        # derivative L2 norms (exact quadrature, polynomial of degree <= 2N)
        nrm = {}
        for k in range(7):
            wv = WV(0, k)
            nrm[k] = [sum((V[k][qq, i]*wv[qq, i] for qq in range(nq)), arb(0)).sqrt() for i in range(self.nb)]
        self.nrm = nrm
        # Gram pieces
        h4 = self.h**(-4)
        Gi = [arb_mat(self.nb, self.nb) for _ in range(4)]
        Gerr = [arb_mat(self.nb, self.nb) for _ in range(4)]
        Wd = {}
        for (ka, kb, e), poly in gram_terms().items():
            Mab = V[ka].transpose()*WV(e, kb)
            for i, c in enumerate(poly):
                if c: Gi[i] += Mab*(c*h4)
            if e < 0:
                outer = arb_mat(self.nb, 1, nrm[ka])*arb_mat(1, self.nb, nrm[kb])
                for i, c in enumerate(poly):
                    if c: Gerr[i] += outer*(abs(c)*h4*uerr[e])
        for i in range(4):
            Ge = Gerr[i] + Gerr[i].transpose()
            E = arb_mat(self.nb, self.nb, [arb(0, Ge[r_, s_].upper()) for r_ in range(self.nb) for s_ in range(self.nb)])
            Gi[i] = (Gi[i] + Gi[i].transpose())*arb(0.5) + E
        self.G = Gi
        # ---- high block: Legendre coefficients of W = -h^-4 u L^3 v for indices K'-3 .. K'+2+D, then Ã^3, keep >= K'
        k0, k1 = Kp - 3, N + D + 1
        Pk = leg_table(nq, k1, 0)[0]                                 # nq x (k1+1)
        sel = arb_mat(k1+1, k1 - k0 + 1, [arb(1) if r_ == k0 + c_ else arb(0) for r_ in range(k1+1) for c_ in range(k1 - k0 + 1)])
        Pk = Pk*sel                                                  # nq x nk
        scale = arb_mat(k1-k0+1, k1-k0+1, [arb(2*(k0+i)+1)/2 if i == j else arb(0) for i in range(k1-k0+1) for j in range(k1-k0+1)])
        Wc = [arb_mat(k1-k0+1, self.nb) for _ in range(4)]
        PkT = Pk.transpose()
        rem = [[arb(0)]*self.nb for _ in range(4)]
        for (i, ka, e, c) in ULLL:
            Wc[i] += scale*(PkT*WV(e, ka))*(-c*h4)
            if e < 0:
                for r_ in range(self.nb): rem[i][r_] += abs(c)*h4*uerr[e]*nrm[ka][r_]
        # Ã^3 in coefficient space: Ã P_j = (P_{j-1} - P_{j+1})/(2j+1), j >= 1 ; rows kept: K' .. k1+3
        def Atil(M, lo):   # M rows = indices lo..lo+n-1 ; returns rows lo+1 .. lo+n (drop lo-1: below range, only need >= K')
            n = M.nrows()
            T = arb_mat(n+1, n, [arb(0)]*((n+1)*n))
            ent = [[arb(0)]*n for _ in range(n+1)]
            for c_ in range(n):
                j = lo + c_
                # output index j-1 -> row (j-1)-(lo+1) = c_-2 ; j+1 -> row c_
                if c_ - 2 >= 0: ent[c_-2][c_] = arb(1)/(2*j+1)
                ent[c_][c_] = arb(-1)/(2*j+1)
            T = arb_mat(ent)
            return T*M, lo + 1
        Bi = []
        for i in range(4):
            M_, lo = Wc[i], k0
            for _ in range(3): M_, lo = Atil(M_, lo)
            assert lo == Kp
            nrow = M_.nrows()
            nsc = arb_mat(nrow, nrow, [(arb(2)/(2*(lo+r_)+1)).sqrt() if r_ == c_ else arb(0) for r_ in range(nrow) for c_ in range(nrow)])
            Bi.append(nsc*M_)                                        # rows: orthonormal-Legendre coords of g_H
        self.B = Bi
        # remainder: ||Pi Ã^3 (v^(a)(u^e - pi_e))|| <= 2 sqrt2 ||v^(a)|| eps_e  (||Ã||_{L2} <= sqrt2)
        self.rem = [[x*2*arb(2).sqrt() for x in rem[i]] for i in range(4)]
        # alpha pieces: a(t_H) >= alpha ||g||^2
        K = Kp
        e1 = 1/(arb((K-1)*K)).sqrt(); e2 = e1/(arb((K-2)*(K-1))).sqrt(); e3 = e2/(arb((K-3)*(K-2))).sqrt()
        self.eps = (e1, e2, e3)
        # float mirrors
        self.Gf = [np.array([[float(G_[r_, s_].mid()) for s_ in range(self.nb)] for r_ in range(self.nb)]) for G_ in self.G]
        self.Bf = [np.array([[float(B_[r_, s_].mid()) for s_ in range(self.nb)] for r_ in range(B_.nrows())]) for B_ in self.B]
        self.remf = [np.array([float(x.upper()) for x in r_]) for r_ in self.rem]

    def alpha(self, mu):
        r1 = self.rho - 1; e1, e2, e3 = self.eps
        dl = ((self.rho + 1)/r1).sqrt()*(e1/r1 + (1 + mu)*e2/r1**2 + 2*mu*e3/r1**3)
        assert dl < 1, "delta >= 1: raise K'"
        return (1 - dl)**2*r1*self.h**(-4), dl

    def local(self, mu, s, exact=True):
        """local quadratic form K_hat (nodal 6 | J-bubbles | T_L), T_H eliminated."""
        nb, nT = self.nb, self.nT
        tl = list(range(nb - nT, nb))
        if exact:
            mua = arb(mu); pw = [arb(1), mua, mua**2, mua**3]
            G = self.G[0] + self.G[1]*pw[1] + self.G[2]*pw[2] + self.G[3]*pw[3]
            B = self.B[0] + self.B[1]*pw[1] + self.B[2]*pw[2] + self.B[3]*pw[3]
            sa = arb(s)
            dsc = arb_mat(nb, nb, [(1 - sa if i in tl else arb(1)) if i == j else arb(0) for i in range(nb) for j in range(nb)])
            Bs = B*dsc
            remv = [sum((self.rem[i][r_]*pw[i] for i in range(4)), arb(0))*(1 - sa if r_ in tl else 1) for r_ in range(nb)]
            rem2 = sum((x*x for x in remv), arb(0))
            al, _ = self.alpha(mua)
            den = (1 - sa)*al
            corr = (Bs.transpose()*Bs)*((1 + arb(ETA))/den)
            K = G - corr
            # - s * G restricted to T_L block ; - (1+1/eta) rem2/den * I
            sub = arb_mat(nb, nb, [(sa*G[i, j] if (i in tl and j in tl) else arb(0)) + ((1 + 1/arb(ETA))*rem2/den if i == j else arb(0))
                                   for i in range(nb) for j in range(nb)])
            return K - sub
        pw = [1.0, mu, mu**2, mu**3]
        G = sum(self.Gf[i]*pw[i] for i in range(4)); B = sum(self.Bf[i]*pw[i] for i in range(4))
        d = np.ones(nb); d[tl] = 1 - s
        Bs = B*d[None, :]
        r1 = float(self.rho.mid()) - 1; e1, e2, e3 = [float(x.mid()) for x in self.eps]
        dl = np.sqrt((r1 + 2)/r1)*(e1/r1 + (1 + mu)*e2/r1**2 + 2*mu*e3/r1**3)
        al = (1 - dl)**2*r1*float(self.h.mid())**(-4)
        K = G - (Bs.T @ Bs)/((1 - s)*al)
        K[np.ix_(tl, tl)] -= s*G[np.ix_(tl, tl)]
        return K

# ---------------- global assembly ----------------
def node_dofs(ne):
    """global index of (node, j); node 0: only j=2; last node: none."""
    idx = {}; n = 0
    for nd in range(ne + 1):
        for j in range(3):
            if nd == 0 and j < 2: continue
            if nd == ne: continue
            idx[(nd, j)] = n; n += 1
    return idx, n

def float_ok(els, m, s):
    mu = float(m*m); idx, n = node_dofs(len(els)); S = np.zeros((n, n))
    for e, el in enumerate(els):
        K = el.local(mu, s, exact=False)
        I = list(range(6, el.nb)); Nn = list(range(6))
        KII = K[np.ix_(I, I)]
        try: c = sla.cho_factor(KII)
        except np.linalg.LinAlgError: return False
        Se = K[np.ix_(Nn, Nn)] - K[np.ix_(Nn, I)] @ sla.cho_solve(c, K[np.ix_(I, Nn)])
        loc = [(e, 0), (e, 1), (e, 2), (e+1, 0), (e+1, 1), (e+1, 2)]
        for a_, ka in enumerate(loc):
            if ka not in idx: continue
            for b_, kb in enumerate(loc):
                if kb not in idx: continue
                S[idx[ka], idx[kb]] += Se[a_, b_]
    try: np.linalg.cholesky(S); return True
    except np.linalg.LinAlgError: return False

def s_float(els, m, tol=2e-5):
    lo, hi = 0.0, 0.999
    while hi - lo > tol:
        mid = (lo + hi)/2
        if float_ok(els, m, mid): lo = mid
        else: hi = mid
    return lo

def gersh_lower(Mx):
    n = Mx.nrows(); best = None
    for i in range(n):
        off = arb(0)
        for k in range(n):
            if k != i: off += abs(Mx[i, k])
        d = Mx[i, i] - off
        best = d if best is None else (d if d.lower() < best.lower() else best)
    return best

def to_arb(A):
    return arb_mat([[arb(float(x)) for x in r] for r in A.tolist()])

def cert(els, m, s):
    """rigorous: True iff Q_s >= 0 (so s*(m) >= s) is proved."""
    mu = m*m; idx, n = node_dofs(len(els))
    S = [[arb(0)]*n for _ in range(n)]
    info = []
    for e, el in enumerate(els):
        K = el.local(mu, s, exact=True)
        nb = el.nb; I = list(range(6, nb)); ni = len(I)
        Kf = np.array([[float(K[r_, c_].mid()) for c_ in range(nb)] for r_ in range(nb)])
        KII = Kf[6:, 6:]; KIN = Kf[6:, :6]
        dsc = 1/np.sqrt(np.diag(KII))
        Lc = np.linalg.cholesky(KII*dsc[:, None]*dsc[None, :])
        Zf = np.linalg.inv(Lc)*dsc[None, :]
        Xf = np.linalg.solve(KII, KIN)
        Z, X = to_arb(Zf), to_arb(Xf)
        sel_I = arb_mat(nb, ni, [arb(1) if r_ == 6 + c_ else arb(0) for r_ in range(nb) for c_ in range(ni)])
        sel_N = arb_mat(nb, 6, [arb(1) if r_ == c_ else arb(0) for r_ in range(nb) for c_ in range(6)])
        KIIa = sel_I.transpose()*K*sel_I; KINa = sel_I.transpose()*K*sel_N; KNNa = sel_N.transpose()*K*sel_N
        E = Z*KIIa*Z.transpose()
        lam = gersh_lower(E)
        if not (lam > 0): return False, dict(fail="interior", e=e+1, lam=float(lam.mid()))
        R = KINa - KIIa*X
        F = Z*R
        St = KNNa - X.transpose()*KINa - KINa.transpose()*X + X.transpose()*KIIa*X - (F.transpose()*F)/lam
        info.append(float(lam.lower()))
        loc = [(e, 0), (e, 1), (e, 2), (e+1, 0), (e+1, 1), (e+1, 2)]
        for a_, ka in enumerate(loc):
            if ka not in idx: continue
            for b_, kb in enumerate(loc):
                if kb not in idx: continue
                S[idx[ka]][idx[kb]] += St[a_, b_]
    Sa = arb_mat(S)
    Sf = np.array([[float(x.mid()) for x in r] for r in S])
    Sf = (Sf + Sf.T)/2
    d = 1/np.sqrt(np.diag(Sf))
    try: Lc = np.linalg.cholesky(Sf*d[:, None]*d[None, :])
    except np.linalg.LinAlgError: return False, dict(fail="global-float")
    Zf = np.linalg.inv(Lc)*d[None, :]; Z = to_arb(Zf)
    g = gersh_lower(Z*Sa*Z.transpose())
    return bool(g > 0), dict(glob_gersh=float(g.lower()), interior_lam_min=min(info))

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--m", default=None); ap.add_argument("--range", default=None)
    ap.add_argument("--slice", default=None); ap.add_argument("--out", default=None)
    ap.add_argument("--D", type=int, default=40); ap.add_argument("--slack", type=float, default=1e-3)
    ap.add_argument("--elements", default=None)
    A = ap.parse_args()
    if A.m: ms = [int(x) for x in A.m.split(',')]
    elif A.range:
        pr = [int(x) for x in A.range.split(':')]; ms = list(range(pr[0], pr[1] + 1, pr[2] if len(pr) > 2 else 1))
    else: ms = [0, 151, 302, 452, 603]
    if A.slice:
        i, n = map(int, A.slice.split('/')); ms = ms[i::n]
    t0 = time.time()
    ids = [int(x) - 1 for x in A.elements.split(',')] if A.elements else list(range(28))
    els = []
    for i in ids:
        t1 = time.time(); els.append(Element(i, D=A.D))
        print("# built e%02d p=%d K'=%d nb=%d nq=%d (%.1fs)" % (i+1, P80[i], els[-1].Kp, els[-1].nb, els[-1].nq, time.time()-t1), flush=True)
    if A.elements:   # sub-layout diagnostics only (not the certificate)
        print("# WARNING: element subset -> not the 80 layout certificate")
    out = open(A.out, 'a') if A.out else None
    for m in ms:
        t1 = time.time()
        if m > MGLOB:
            rec = dict(m=m, s_float=1.0, s_cert=1.0, certified=True, note="no J content")
        else:
            sf = s_float(els, m)
            s = np.floor(sf*(1 - A.slack)*1e4)/1e4
            ok, inf = cert(els, m, s)
            tries = 0
            while not ok and tries < 3:
                s = np.floor(s*(1 - 10*A.slack*(tries+1))*1e4)/1e4; ok, inf = cert(els, m, s); tries += 1
            rec = dict(m=m, s_float=sf, s_cert=float(s), certified=bool(ok), **inf)
        rec["time"] = round(time.time() - t1, 1)
        print(json.dumps(rec), flush=True)
        if out: out.write(json.dumps(rec) + "\n"); out.flush()
    print("# total %.1fs" % (time.time() - t0))
