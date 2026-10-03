#!/usr/bin/env python3
"""dd_tables.py -- arb-computed quadrature / basis / test-field / base-flow / closure tables for the
double-double defect evaluation (doc 92 §4-§5 fix, round v22 item B12 part 1).

Every quantity the dd residual (defect_dd.py) consumes that is not the unknown (c, Omega) is computed
HERE in arb (python-flint, `prec` bits, default 200) and then rounded to double-double:

    to_dd(v):  hi = RN(mid v),  lo = RN(mid(v - hi))  ;  stored bound  |hi + lo - v| <= err  (arb upper,
               includes the arb radius).   Entries with |v| < FLUSH = 2^-448 (v29) are flushed to 0 and their
               |v| is booked separately as an ABSOLUTE error (err_abs) -- this keeps every dd product in the
               normal range (defect_dd asserts it at run time), see 92 §6.4.

Tables (all at the EXACT Gauss-Legendre nodes of every element [a_e, b_e]; a_e, b_e = the float64 mesh values,
which define the mesh):
  quadrature   r_q, ri = 1/r_q, W_q = 2 pi (b-a)/2 w_i r_q                 (nq,)
  unknown/test Pr = P0 ri, P1, S0 = -(P2 + P1 ri), S1 = P0 ri^2,
               T0 = -(P3 + P2 ri - P1 ri^2), T1 = P1 ri^2 - 2 P0 ri^3,   SR0 = S0 ri, SR1 = S1 ri      (nq, n)
               [so zeta = S0 + m^2 S1, zeta' = T0 + m^2 T1, u_r = i m Pr, u_th = -P1 for the unknown, and
                (Ay)_r = i m (SR0 + m^2 SR1) + |m|(pa Q1 - pb Q2),  (Ay)_th = -(T0 + m^2 T1) + i m (pa Q1 + pb Q2)]
  pressure     pa, pb (2M+1, n) solved IN ARB (72 P0; gal_core._pi_coef's float 2x2 solve is NOT reused);
               Q1 = (r/R)^|m| ri,  Q2 = r^-|m| ri    (M+1, nq)
  base flow    psi_base = f(r) sin th, f = r - 2 + 1/r: (u_r, u_th, zeta, zeta') at m = +1, -1  (4, 2, nq)
               [zeta_base = -2 sin th / r^2 exactly]
  endpoints    PR (4, n) = phi_j^(d)(R),  P3one (n,) = phi_j'''(1),  FR (4,) = f^(d)(R) (base trace)
  constants    nu = 2/Re, nupi = nu pi, invR, invR2, invR3
  closure (Omega-dependent, built at run time by closure_tables): ring matrices E[b,m] = e^{i m th_b},
               Einv[m,b] = e^{-i m th_b}/N, and per harmonic k the gal_bc.Closure.symbol pieces q2, tsin, rs
               (over b) and Rm (over m), from the exact arb value Omega = Om_hi + Om_lo.

The basis is the EXACT C^2 basis of gal_basis: quintic Hermite vertex pieces with the exact rational Hermite
coefficients (gal_basis._HC is a float64 linear solve and is only ~u-accurate) times the arb scale
(h_e/2)^q / hnode^q, and bubbles (1-xi^2)^3 Phat_n with the exact L2((1-xi^2)^3) normalisation.

rule="gauss" (default): exact Gauss rule (the certified discrete problem).
rule="float": the float64 rule gal_core uses (core.rq, core.wq taken as exact numbers) -- ONLY for the
               float-vs-arb sync check (it is NOT an admissible rule, 92 §4).

Cache: dd tables of rule="gauss" are cached to <cache_dir>/ddtab_<hash>.npz (hash of mesh, p, npts, M, R,
Re, prec, VERSION).  Usage:  python3 dd_tables.py E p M  (build + report error bounds).
"""
import os, sys, json, hashlib, math, time
from fractions import Fraction
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import flint                                    # noqa: E402
from flint import arb, acb                      # noqa: E402

VERSION = "v22-1"
U2 = 2.0 ** -106
FLUSH = 2.0 ** -448          # v29: was 2^-500; products of two unflushed components must stay >= 2^-900 (defect_dd._chk); S2 (M=160) hit 2^-994
CACHE_DIR = os.environ.get("GAL_DD_CACHE", os.path.join(HERE, "_ddcache"))
I = acb(0, 1)


# ============================================================ exact basis in arb
def hermite_exact():
    """exact rational coefficients (monomial in xi) of the quintic Hermite shapes, column 3s+q."""
    A = [[Fraction(0)] * 6 for _ in range(6)]
    for s, x in enumerate((-1, 1)):
        for q in range(3):
            for k in range(q, 6):
                f = 1
                for t in range(k - q + 1, k + 1):
                    f *= t
                A[3 * s + q][k] = Fraction(f) * Fraction(x) ** (k - q)
    # solve A C = I exactly (Gauss-Jordan)
    n = 6
    M = [row[:] + [Fraction(int(i == j)) for j in range(n)] for i, row in enumerate(A)]
    for c in range(n):
        p = next(r for r in range(c, n) if M[r][c] != 0)
        M[c], M[p] = M[p], M[c]
        pv = M[c][c]
        M[c] = [v / pv for v in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [a - f * b for a, b in zip(M[r], M[c])]
    return [[M[i][n + j] for j in range(n)] for i in range(n)]      # C[k][col]


_HX = hermite_exact()


def A_(x):
    return arb(float(x)) if not isinstance(x, (arb, Fraction)) else (arb(x.numerator) / x.denominator if isinstance(x, Fraction) else x)


def _vertex_pieces(basis):
    """per element: list of (j, [arb coeffs in xi]) for the vertex functions, rebuilt exactly
    (same dof order as gal_basis.RadialBasis.__init__)."""
    E = len(basis.elems)
    hA = [arb(float(b)) - arb(float(a)) for a, b in basis.elems]      # exact element widths
    pieces = [[] for _ in range(E)]
    nN = E + 1
    for i in range(nN):
        adj = [e for e in (i - 1, i) if 0 <= e < E]
        # hnode[i] is one adjacent float width: take the matching exact width
        ee = [e for e in adj if basis.h[e] == basis.hnode[i]]
        assert ee, "hnode not an adjacent element width"
        hn = hA[ee[0]]
        for q in range(3):
            if i == 0 and q < 2:
                continue
            j = basis.vertex_idx[(i, q)]
            for e, s in ((i - 1, 1), (i, 0)):
                if 0 <= e < E:
                    fac = (hA[e] / 2) ** q / hn ** q
                    coef = [A_(_HX[k][3 * s + q]) * fac for k in range(6)]
                    pieces[e].append((j, coef))
    return pieces


def _poly_der_eval(coef, x, d):
    """d-th derivative of sum coef[k] x^k at arb x."""
    out = arb(0)
    for k in range(len(coef) - 1, d - 1, -1):
        f = 1
        for t in range(k - d + 1, k + 1):
            f *= t
        out = out * x + coef[k] * f
    return out


def _jacobi_sym(nmax, a, x):
    """[P_n^{(a,a)}(x) for n = 0..nmax] by the three-term recurrence (exact rational coefficients)."""
    P = [arb(1)]
    if nmax >= 1:
        P.append(arb(a + 1) * x)                    # P_1^{(a,a)} = (a+1) x
    for n in range(2, nmax + 1):
        c1 = 2 * n * (n + 2 * a) * (2 * n + 2 * a - 2)
        c2 = (2 * n + 2 * a - 1) * (2 * n + 2 * a) * (2 * n + 2 * a - 2)
        c3 = 2 * (n + a - 1) * (n + a - 1) * (2 * n + 2 * a)
        P.append((c2 * x * P[n - 1] - c3 * P[n - 2]) / c1)
    return P


_W = [1, 0, -3, 0, 3, 0, -1]                       # (1 - xi^2)^3


def _bubbles(nmax, x, dmax=3):
    """B[n][d] = d-th xi-derivative of (1-xi^2)^3 Phat_n(xi), n = 0..nmax, exact normalisation."""
    Wd = [_poly_der_eval([arb(c) for c in _W], x, d) for d in range(dmax + 1)]
    J = {k: _jacobi_sym(max(nmax - k, 0), 3 + k, x) for k in range(dmax + 1)}
    out = []
    for n in range(nmax + 1):
        norm = arb(2) ** 7 / (2 * n + 7) * arb(n + 4).gamma() ** 2 / (arb(n + 7).gamma() * arb(n + 1).gamma())
        rs = 1 / norm.sqrt()
        dP = []
        for k in range(dmax + 1):
            if k > n:
                dP.append(arb(0))
            else:
                f = arb(n + 7 + k).gamma() / (arb(n + 7).gamma() * arb(2) ** k)
                dP.append(f * J[k][n - k] * rs)
        row = []
        for d in range(dmax + 1):
            s = arb(0)
            for k in range(d + 1):
                s += math.comb(d, k) * Wd[d - k] * dP[k]
            row.append(s)
        out.append(row)
    return out


def basis_eval_arb(basis, pieces, e, xis, dmax=3):
    """{j: [[phi_j^(d)(r(xi)) for d] for xi in xis]} on element e (r-derivatives)."""
    a, b = basis.elems[e]
    s = 2 / (arb(float(b)) - arb(float(a)))
    res = {}
    for j, coef in pieces[e]:
        res[j] = [[_poly_der_eval(coef, x, d) * s ** d for d in range(dmax + 1)] for x in xis]
    bub = [(j, nb) for (ee, nb), j in basis.bubble_idx.items() if ee == e]
    if bub:
        nmax = max(nb for _, nb in bub)
        vals = [_bubbles(nmax, x, dmax) for x in xis]
        for j, nb in bub:
            res[j] = [[vals[i][nb][d] * s ** d for d in range(dmax + 1)] for i in range(len(xis))]
    return res


def gauss_rule_arb(npts):
    """ascending exact Gauss-Legendre nodes/weights on [-1, 1]."""
    out = [arb.legendre_p_root(npts, k, weight=True) for k in range(npts)]
    return [x for x, _ in out][::-1], [w for _, w in out][::-1]


# ============================================================ arb tables
def arb_tables(core, rule="gauss", prec=200, Re=None):
    """all static tables in arb: dict name -> numpy object array of arb/acb."""
    flint.ctx.prec = prec
    basis, M = core.basis, core.M
    n, E = basis.n, len(basis.elems)
    Re = Re if Re is not None else 2.0 / core.nu
    R = arb(float(basis.nodes[-1]))
    pieces = _vertex_pieces(basis)
    npts = core.npts
    xs, ws = gauss_rule_arb(npts)
    rq, Wq, Ptab = [], [], []                        # Ptab: list over q of (4, n) arb
    q_off = 0
    for e, (a, b) in enumerate(basis.elems):
        aA, bA = arb(float(a)), arb(float(b))
        if rule == "gauss":
            rr = [(aA + bA) / 2 + (bA - aA) / 2 * x for x in xs]
            WW = [2 * arb.pi() * (bA - aA) / 2 * w * r for w, r in zip(ws, rr)]
            xis = xs
        elif rule == "float":
            rf = core.rq[q_off:q_off + npts]
            wf = core.wq[q_off:q_off + npts]
            assert np.all((rf >= a) & (rf <= b))
            rr = [arb(float(v)) for v in rf]
            WW = [2 * arb.pi() * arb(float(w)) * arb(float(v)) for w, v in zip(wf, rf)]
            xis = [(2 * r - aA - bA) / (bA - aA) for r in rr]
        else:
            raise ValueError(rule)
        q_off += npts
        ev = basis_eval_arb(basis, pieces, e, xis)
        for i in range(npts):
            P = np.full((4, n), arb(0), dtype=object)
            for j, vals in ev.items():
                for d in range(4):
                    P[d, j] = vals[i][d]
            Ptab.append(P)
        rq += rr
        Wq += WW
    nq = len(rq)
    ri = [1 / r for r in rq]
    T = {}
    T["r"] = np.array(rq, dtype=object)
    T["ri"] = np.array(ri, dtype=object)
    T["W"] = np.array(Wq, dtype=object)
    names = ("Pr", "P1", "S0", "S1", "T0", "T1", "SR0", "SR1")
    tabs = {k: np.full((nq, n), arb(0), dtype=object) for k in names}
    for q in range(nq):
        P0, P1, P2, P3 = Ptab[q]
        x = ri[q]
        x2, x3 = x * x, x * x * x
        for j in range(n):
            p0, p1, p2, p3 = P0[j], P1[j], P2[j], P3[j]
            if p0 == 0 and p1 == 0 and p2 == 0 and p3 == 0:
                continue
            S0 = -(p2 + p1 * x)
            S1 = p0 * x2
            tabs["Pr"][q, j] = p0 * x
            tabs["P1"][q, j] = p1
            tabs["S0"][q, j] = S0
            tabs["S1"][q, j] = S1
            tabs["T0"][q, j] = -(p3 + p2 * x - p1 * x2)
            tabs["T1"][q, j] = p1 * x2 - 2 * p0 * x3
            tabs["SR0"][q, j] = S0 * x
            tabs["SR1"][q, j] = S1 * x
    T.update(tabs)
    # ---- base flow psi_base = f sin th, coefficient of e^{+-i th} = +- f/(2i)
    base = np.full((4, 2, nq), acb(0), dtype=object)
    for q in range(nq):
        r, x = rq[q], ri[q]
        g = [r - 2 + x, 1 - x * x, 2 * x ** 3, -6 * x ** 4]
        for s_i, (m, sg) in enumerate(((1, 1), (-1, -1))):
            p = [sg * gd / (2 * I) for gd in g]
            p0, p1, p2, p3 = p
            base[0, s_i, q] = I * m * p0 * x
            base[1, s_i, q] = -p1
            base[2, s_i, q] = -(p2 + p1 * x - m * m * p0 * x * x)
            base[3, s_i, q] = -(p3 + p2 * x - p1 * x * x - m * m * p1 * x * x + 2 * m * m * p0 * x ** 3)
    T["base"] = base
    # ---- endpoint tables
    one = arb(float(basis.nodes[0]))
    PR = np.full((4, n), arb(0), dtype=object)
    P3one = np.full((n,), arb(0), dtype=object)
    ev1 = basis_eval_arb(basis, pieces, 0, [arb(-1)])
    evR = basis_eval_arb(basis, pieces, E - 1, [arb(1)])
    P1end = np.full((4, n), arb(0), dtype=object)
    for j, v in ev1.items():
        for d in range(4):
            P1end[d, j] = v[0][d]
    for j, v in evR.items():
        for d in range(4):
            PR[d, j] = v[0][d]
    P3one[:] = P1end[3]
    T["PR"], T["P3one"] = PR, P3one
    T["FR"] = np.array([R - 2 + 1 / R, 1 - 1 / R ** 2, 2 / R ** 3, -6 / R ** 4], dtype=object)
    assert one == 1
    # ---- pressure harmonics (72 P0) in arb
    mv = list(range(-M, M + 1))
    pa = np.full((2 * M + 1, n), acb(0), dtype=object)
    pb = np.full((2 * M + 1, n), acb(0), dtype=object)
    for mi, m in enumerate(mv):
        mu = abs(m)
        if mu == 0:
            continue
        eps = R ** (-mu)
        det = arb(mu) ** 2 / R * (1 - eps * eps)
        for j in range(n):
            z1 = -(P1end[2, j] + P1end[1, j] - m * m * P1end[0, j])
            zR = -(PR[2, j] + PR[1, j] / R - m * m * PR[0, j] / R ** 2)
            if z1 == 0 and zR == 0:
                continue
            g1 = -I * m * z1
            gR = -I * m * zR / R
            pa[mi, j] = (g1 * (-mu * eps / R) + mu * gR) / det
            pb[mi, j] = (mu * eps * gR - mu / R * g1) / det
    T["pa"], T["pb"] = pa, pb
    Q1 = np.full((M + 1, nq), arb(0), dtype=object)
    Q2 = np.full((M + 1, nq), arb(0), dtype=object)
    for q in range(nq):
        a1, a2 = rq[q] / R, ri[q]
        v1, v2 = ri[q], ri[q]
        for mu in range(M + 1):
            Q1[mu, q], Q2[mu, q] = v1, v2
            v1, v2 = v1 * a1, v2 * a2
    T["Q1"], T["Q2"] = Q1, Q2
    nu = arb(2) / arb(float(Re))
    T["const"] = {"nu": nu, "nupi": nu * arb.pi(), "invR": 1 / R, "invR2": 1 / R ** 2, "invR3": 1 / R ** 3,
                  "R": R}
    T["meta"] = {"rule": rule, "prec": prec, "Re": float(Re), "M": M, "n": n, "nq": nq, "npts": npts,
                 "elems": [list(map(float, el)) for el in basis.elems], "p": list(basis.p)}
    return T


# ============================================================ closure (Omega-dependent) tables in arb
def closure_tables_arb(M, K, Om_h, Om_l, R=100.0, Re=65.0, prec=200):
    """ring matrices and gal_bc.Closure.symbol pieces for k = -K..K at Omega = Om_h + Om_l (exact)."""
    flint.ctx.prec = prec
    N = 2 * M + 1
    Om = arb(float(Om_h)) + arb(float(Om_l))
    R_ = arb(float(R))
    lam = arb(float(Re)) / 4                           # 1/(2 nu), nu = 2/Re
    # e^{2 pi i t/N}, t = 0..N-1
    ex = [acb(arb.cos_pi(arb(2 * t) / N), arb.sin_pi(arb(2 * t) / N)) for t in range(N)]
    mv = list(range(-M, M + 1))
    E = np.empty((N, N), dtype=object)
    Einv = np.empty((N, N), dtype=object)
    for b in range(N):
        for mi, m in enumerate(mv):
            E[b, mi] = ex[(m * b) % N]
            Einv[mi, b] = ex[(-m * b) % N] / N
    cs = [arb.cos_pi(arb(2 * b) / N) for b in range(N)]
    sn = [arb.sin_pi(arb(2 * b) / N) for b in range(N)]
    q2 = np.empty((2 * K + 1, N), dtype=object)
    ts = np.empty((2 * K + 1, N), dtype=object)
    rs = np.empty((2 * K + 1, N), dtype=object)
    Rm = np.empty((2 * K + 1, N), dtype=object)
    for ki, k in enumerate(range(-K, K + 1)):
        lam_e = I * k * Om
        mu = (lam * lam + 2 * lam * lam_e).sqrt()      # principal branch: Re >= 0 (gal_bc.mu_of)
        z = mu * R_
        t = lam / mu
        j2 = 1 - 1 / z
        for b in range(N):
            c, s = cs[b], sn[b]
            qq = z * (t * c - 1) - arb(1) / 2 + j2 / (8 * z) + j2 * (z * t * t * s * s / 2 + (t / 2) * c)
            q2[ki, b] = qq
            ts[ki, b] = j2 * t * s
            rs[ki, b] = 1 / (1 - qq)
        for mi, m in enumerate(mv):
            Rm[ki, mi] = j2 * (z - (z * z + m * m).sqrt())
    return {"E": E, "Einv": Einv, "q2": q2, "tsin": ts, "rs": rs, "Rm": Rm}


# ============================================================ Oseen wake source (v23, REFEREE v22 92v2 ssrc)
# gal_bc.Closure._ssrc / omann.border:  s_m = (i m / (2 pi nu)) I_|m|,
#     I_m = int_1^oo u^-m K_1(z0 u) I_m(z0 u) du,   z0 = lam R = Re R / 4   (m != 0; s_0 = 0).
# gal_bc evaluates I_m with scipy quad (epsrel 1e-11 on [1, 1+80/m], 1e-9 on [.., 200]) plus the leading
# asymptotic tail 200^-m/(2 z0 m): a float input with NO rigorous error.  Here I_m is ENCLOSED:
#   [1, U_m]: acb.integral (rigorous, analytic check Re u > 0) on [1, 1+80/m] and then dyadic panels;
#   [U_m, oo): 0 <= tail <= (C_K + C_e(x0)) / (z0 m U_m^m),  x0 = z0 U_m, from the ELEMENTARY bounds (x > 0)
#     e^-x I_m(x) <= e^-x I_0(x) <= (1/2) sqrt(pi/(2x))             [1 - cos t >= 2 t^2/pi^2 on [0, pi]]
#     e^x K_1(x) = int_0^oo e^{-x(sqrt(1+s^2)-1)} ds
#                <= (1/2) sqrt(pi (1+sqrt2)/x) + e^{-(sqrt2-1)x}/((sqrt2-1)x)   [split s <= 1 / s >= 1]
#   so K_1 I_m (x) <= (C_K + C_e)/x,  C_K = (pi/4) sqrt((1+sqrt2)/2) = 0.863,
#   C_e(x0) = e^{-(sqrt2-1)x0} sqrt(pi/(8 x0))/(sqrt2-1)  (x >= x0);  int_U^oo u^-m du/(z0 u) = 1/(z0 m U^m).
#   U_m is doubled until tail <= 2^-118 * (partial integral)  (integrand > 0 => partial <= I_m).
# The result is an arb ball containing the true s_m; to_dd_table books its radius in the dd rounding bound.
def oseen_integral_arb(m, z0, prec=200, rel=-118):
    flint.ctx.prec = prec
    m = int(m)
    assert m >= 1

    def g(u, an):
        if an and not (u.real > 0):
            return acb(arb("nan"))
        x = z0 * u
        return u ** (-m) * x.bessel_k(1, scaled=True) * x.bessel_i(m, scaled=True)
    tol = arb(2) ** (rel - 4)
    a = arb(1)
    b = arb(1) + arb(80) / m
    tot = acb.integral(g, a, b, rel_tol=tol).real
    a = b
    s2 = arb(2).sqrt()
    CK = arb.pi() / 4 * ((1 + s2) / 2).sqrt()
    npan = 1
    while True:
        x0 = z0 * a
        Ce = (-(s2 - 1) * x0).exp() * (arb.pi() / (8 * x0)).sqrt() / (s2 - 1)
        tail = (CK + Ce) / (z0 * m * a ** m)
        if tot.lower() > 0 and tail < arb(2) ** rel * tot.lower():
            break
        b = 2 * a
        tot += acb.integral(g, a, b, rel_tol=tol).real
        a = b
        npan += 1
        if npan > 400:
            raise RuntimeError(f"oseen_integral_arb m={m}: tail not converged")
    t = float(tail.upper())
    return tot + arb(t / 2, t / 2), npan


def ssrc_arb(M, R=100.0, Re=65.0, prec=200):
    """acb array (2M+1,) enclosing gal_bc's Oseen wake source s_m, m = -M..M (s_0 = 0)."""
    flint.ctx.prec = prec
    z0 = arb(float(Re)) / 4 * arb(float(R))
    pre = arb(float(Re)) / (4 * arb.pi())                   # 1/(2 pi nu), nu = 2/Re
    out = np.empty(2 * M + 1, dtype=object)
    out[M] = acb(0)
    for am in range(1, M + 1):
        Im, _ = oseen_integral_arb(am, z0, prec)
        flint.ctx.prec = prec
        for m in (am, -am):
            out[M + m] = acb(0, pre * m * Im)
    return out


def ssrc_dd(M, R=100.0, Re=65.0, prec=200, cache=True):
    """dd table {'c': (rh, rl, ih, il), 'rel' (u^2), 'abs', 'radius_max'} of ssrc_arb; cached (_ddcache/ssrc_*)."""
    key = hashlib.sha1(json.dumps({"ssrc": 1, "M": int(M), "R": float(R).hex(), "Re": float(Re), "prec": prec,
                                   "flush": FLUSH}).encode()).hexdigest()[:16]
    path = os.path.join(CACHE_DIR, f"ssrc_{key}.npz")
    if cache and os.path.exists(path):
        z = np.load(path, allow_pickle=False)
        return {"c": [z[f"c{i}"] for i in range(4)], "rel": float(z["rel"]), "abs": float(z["abs"]),
                "radius_max": float(z["radius_max"])}
    a = ssrc_arb(M, R, Re, prec)
    comps, rel, ab = to_dd_table(a)
    radmax = max(float(v.imag.rad()) for v in a)
    if cache:
        os.makedirs(CACHE_DIR, exist_ok=True)
        np.savez(path, c0=comps[0], c1=comps[1], c2=comps[2], c3=comps[3], rel=rel, abs=ab, radius_max=radmax)
    return {"c": comps, "rel": rel, "abs": ab, "radius_max": radmax}


# ============================================================ rounding to dd
def _to_dd_scalar(v):
    """v arb or acb -> (rh, rl, ih, il, err_rel_contrib, err_abs_contrib); err = |dd - v| upper."""
    if isinstance(v, acb):
        re, im = v.real, v.imag
    else:
        re, im = v, arb(0)
    out = []
    er = arb(0)
    flushed = False
    for x in (re, im):
        if x == 0:
            out += [0.0, 0.0]
            continue
        if float(abs(x).upper()) < FLUSH:
            out += [0.0, 0.0]
            er += abs(x)
            flushed = True
            continue
        h = float(x.mid())
        l = float((x - arb(h)).mid())
        # canonical
        s = h + l
        l = l - (s - h)
        h = s
        out += [h, l]
        er += abs(arb(h) + arb(l) - x)
    return out, er, flushed


def to_dd_table(a):
    """object array -> (rh, rl, ih, il) float arrays + (err_rel_max [in units of u^2], err_abs_max)."""
    a = np.asarray(a, dtype=object)
    comps = [np.zeros(a.shape) for _ in range(4)]
    rel = 0.0
    ab = 0.0
    for idx, v in np.ndenumerate(a):
        if v == 0:                                  # exact zeros (local support): nothing to round
            continue
        o, er, fl = _to_dd_scalar(v)
        for c, x in zip(comps, o):
            c[idx] = x
        if fl:
            ab = max(ab, float(er.upper()))
        elif o != [0.0, 0.0, 0.0, 0.0]:
            mag = abs(v) if isinstance(v, acb) else abs(v)
            rel = max(rel, float((er / mag).upper()) / U2)
    return comps, rel, ab


def dd_tables_from_arb(T):
    """dict name -> dict(rh, rl, ih, il, err_rel_u2, err_abs); constants too."""
    out = {}
    for k, v in T.items():
        if k in ("meta",):
            continue
        if k == "const":
            for ck, cv in v.items():
                comps, rel, ab = to_dd_table(np.array([cv], dtype=object))
                out["c_" + ck] = {"c": [c[0] for c in comps], "rel": rel, "abs": ab}
            continue
        comps, rel, ab = to_dd_table(v)
        out[k] = {"c": comps, "rel": rel, "abs": ab}
    return out


def _key(core, prec, Re):
    b = core.basis
    s = json.dumps({"v": VERSION, "el": [list(map(float.hex, map(float, e))) for e in b.elems], "p": list(b.p),
                    "npts": core.npts, "M": core.M, "prec": prec, "Re": float(Re), "flush": FLUSH, "hn": [float(h).hex() for h in b.hnode]}
                   | ({"zone": [float(core.zone.r_d).hex(), int(core.zone.M_in)]} if getattr(core, "zone", None) is not None else {}))
    return hashlib.sha1(s.encode()).hexdigest()[:16]


def load_or_build(core, prec=200, Re=None, cache=True, verbose=False):
    """dd tables (rule = gauss) with stored error bounds, cached to .npz."""
    Re = Re if Re is not None else 2.0 / core.nu
    key = _key(core, prec, Re)
    path = os.path.join(CACHE_DIR, f"ddtab_{key}.npz")
    if cache and os.path.exists(path):
        z = np.load(path, allow_pickle=False)
        meta = json.loads(str(z["__meta__"]))
        out = {}
        for name in meta["names"]:
            if name.startswith("c_"):
                out[name] = {"c": list(z[name + "__c"]), "rel": meta["err"][name][0], "abs": meta["err"][name][1]}
            else:
                out[name] = {"c": [z[f"{name}__{i}"] for i in range(4)], "rel": meta["err"][name][0],
                             "abs": meta["err"][name][1]}
        out["__meta__"] = meta
        return out
    t = time.time()
    T = arb_tables(core, "gauss", prec, Re)
    D = dd_tables_from_arb(T)
    meta = dict(T["meta"])
    meta["names"] = list(D.keys())
    meta["err"] = {k: [v["rel"], v["abs"]] for k, v in D.items()}
    meta["key"] = key
    meta["build_s"] = time.time() - t
    D["__meta__"] = meta
    if cache:
        os.makedirs(CACHE_DIR, exist_ok=True)
        arrs = {}
        for k, v in D.items():
            if k == "__meta__":
                continue
            if k.startswith("c_"):
                arrs[k + "__c"] = np.array(v["c"])
            else:
                for i in range(4):
                    arrs[f"{k}__{i}"] = v["c"][i]
        np.savez_compressed(path, __meta__=json.dumps(meta), **arrs)
    if verbose:
        print(f"[dd_tables] built in {meta['build_s']:.1f}s -> {path}")
    return D


def report(D):
    meta = D["__meta__"]
    worst = max(v[0] for v in meta["err"].values())
    wab = max(v[1] for v in meta["err"].values())
    for k, (rel, ab) in meta["err"].items():
        print(f"  {k:8s} max rel rounding err {rel:.3f} u^2   flushed abs {ab:.1e}")
    print(f"[dd_tables] worst rel {worst:.3f} u^2 (bound 1 + 2^-40 per component: RN(hi), RN(lo)); worst flushed abs {wab:.1e}")
    return worst, wab


if __name__ == "__main__":
    from gal_core import Core
    from gal_basis import RadialBasis, uniform_geometric
    E, p, M = (int(a) for a in sys.argv[1:4]) if len(sys.argv) >= 4 else (2, 6, 4)
    core = Core(RadialBasis(uniform_geometric(E, R=100.0), p), 1, M)
    D = load_or_build(core, verbose=True)
    report(D)
