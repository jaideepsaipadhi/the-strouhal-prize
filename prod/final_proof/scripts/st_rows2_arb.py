# 49 -- Lemma ST open rows (b-outer, k=0 Hoelder, e-row) with s-DEPENDENT / weight-truncated kernel bounds, in arb.
#
# Input: the st_arb.py per-t table (rigorous upper bounds of N0=||A_t||, N1=||grad A_t||, M0=|||z|A_t||, M1=|||z|grad A_t||,
# M4A=|||z|^4 A_t|| at grid t in [t0,T]) + orbit local sups (named inputs, JSON as for st_rows.py).
# Everything below is derived from that table by PROVED inequalities (49 §1):
#   (S) semigroup  A_t = H_delta * A_tau  (delta = t - tau):  extra derivatives cost explicit Gaussian L1 norms;
#       moments grow by  |||z|^2 (H*g)|| = |||y|^2 g|| + 4 delta ||g||,  |||z| (H*g)|| <= |||y| g|| + sqrt(pi delta)||g||;
#   (C) crude small-t forms (A = H - H*s, triangle), (T) 4th-order Taylor forms for large t (vanishing moments of s);
#   (H) Hoelder  |||z|^2 A|| <= |||z|A||^{2/3} |||z|^4 A||^{1/3};
#   (IBP) for s != 0:  int_0^inf e^{-ist} X_t dt = int_0^tau + (1/is)[e^{-is tau} X_tau + int_tau^inf e^{-ist} d_t X_t dt],
#         d_t [t^l D A_t(z - p t e1)] = l t^{l-1} D A_t(..) + t^l D(Delta - p d_1)A_t(..);
#   weights  min(c2|z|^2, c1|z|, c0)  (b-outer: w^2 <= min(a^2|z|^2, a w_d |z|, w_d^2) on rho <= |z| <= diam).
# Floats are used only to build grids and to choose tau / rho (a choice can never break an upper bound).
#
# Usage:  python3 st_rows2_arb.py inputs.json --kern st_arb_sandbox.json [--scan]
import sys, json, math, time
from fractions import Fraction as Fr
sys.path.insert(0, __file__.rsplit('/', 1)[0] if '/' in __file__ else '.')
import st_arb as S
from flint import arb, arb_poly, ctx

ctx.prec = 128
PI = arb.pi(); E = arb(1).exp(); SQPI = PI.sqrt(); SQ2 = arb(2).sqrt()
C6E = 4*(6/E - 1)                       # || |u|^2 Delta H_d ||_1 = 4 E[U|U-1|] = 4(6/e - 1), U ~ Exp(1)
HESS0 = 1 + 1/SQ2                       # t || |hess H_t|_F ||_1 <= 1 + 1/sqrt2
HESS1 = SQPI*(arb(3)/2 + SQ2/2)         # sqrt t || |z| |hess H_t|_F ||_1 <= sqrt(pi)(3/2 + 1/sqrt2)
INF = None

def mn(*xs):
    xs = [x for x in xs if x is not None]
    b = xs[0]
    for x in xs[1:]:
        if x.upper() < b.upper(): b = x
    return b

def up(x): return float(x.upper())

# ------------------------------------------------------------------ s moments (arb, t = 0)
def s_moments(hfac=0.1, ws=(3, 7)):
    """|| |y|^m s ||_1 for m = w - 1 (rigorous; same cell machinery as st_arb.eval_t at t = 0)"""
    t = 0.0; edges, R = S.rgrid(t, hfac); tol = 1e-16
    K, lmx = S.choose_K(t, R, tol); ctx.prec = max(S.PREC0, int(lmx - math.log2(tol)) + 80)
    two_pi = 2*arb.pi(); ml = S.m_list(K, t); coef = []
    for k in range(K + 1):
        c = ml[k]/(arb(4)**k*arb(k + 1).gamma()**2)/two_pi
        coef.append(c if k % 2 == 0 else -c); coef.append(arb(0))
    P = [arb_poly(coef[:-1])]
    for d in range(3): P.append(P[-1].derivative())
    pad = [arb(0, S.upf(x)) for x in S.tail_major(K, R, t)]
    crude = {n: S.mom(n + 1, t)/two_pi for n in (2, 3, 4)}
    vals = [[abs(P[d](arb(r)) + pad[d]).upper() for d in range(4)] for r in edges]
    def Bnon(n, a):
        bS = crude[n]
        if a > 1:
            lam = (arb(a)/32)**(arb(1)/3); c = S.contour_Cn(lam, n, 0)*(-lam*arb(a)).exp()
            if c < bS: bS = c
        return bS
    out = {w: arb(0) for w in ws}
    for i in range(len(edges) - 1):
        ea, eb = edges[i], edges[i + 1]; a = arb(ea); b = arb(eb); h2 = (b - a)/2; va, vb = vals[i], vals[i + 1]
        b2 = Bnon(2, ea); e2 = S._mx(va[2], vb[2]) + h2*Bnon(3, ea); B2 = e2 if e2 < b2 else b2
        for w in ws: out[w] += S.cell_int(va[0], vb[0], B2, a, b, w)
    Ra = arb(R); lam = (Ra/32)**(arb(1)/3); C0 = S.contour_Cn(lam, 0, 0)
    res = {w - 1: S.upf(two_pi*out[w] + S.s_tail(Ra, C0, lam, w - 1)) for w in ws}
    ctx.prec = 128
    return res

# ------------------------------------------------------------------ power forms  sum c t^e  (c >= 0 upper bounds)
class PF:
    def __init__(self, d=None): self.d = dict(d or {})
    @staticmethod
    def c(x, e=0): return PF({Fr(e): arb(x)})
    def __add__(self, o):
        d = dict(self.d)
        for e, c in o.d.items(): d[e] = d.get(e, arb(0)) + c
        return PF(d)
    def sc(self, x): return PF({e: c*x for e, c in self.d.items()})
    def mt(self, k): return PF({e + Fr(k): c for e, c in self.d.items()})     # * t^k
    def half(self): return PF({e: c*arb(2)**(-arb(e.numerator)/e.denominator) for e, c in self.d.items()})  # t -> t/2
    def __mul__(self, o):
        d = {}
        for e1, c1 in self.d.items():
            for e2, c2 in o.d.items(): d[e1 + e2] = d.get(e1 + e2, arb(0)) + c1*c2
        return PF(d)
    def ev(self, t):
        t = arb(t); return sum((c*t**(arb(e.numerator)/e.denominator) for e, c in self.d.items()), arb(0))
    def integ(self, A, B):
        """int_A^B (A may be 0, B may be INF); None if divergent"""
        tot = arb(0)
        for e, c in self.d.items():
            if c.upper() == 0: continue
            ef = arb(e.numerator)/e.denominator
            if e == -1:
                if A == 0 or B is INF: return None
                tot += c*(arb(B)/arb(A)).log(); continue
            if A == 0 and e < -1: return None
            if B is INF and e > -1: return None
            hi = arb(0) if B is INF else arb(B)**(ef + 1)
            lo = arb(0) if A == 0 else arb(A)**(ef + 1)
            tot += c*(hi - lo)/(ef + 1)
        return tot

# ------------------------------------------------------------------ the per-t A-norm model
class Model:
    def __init__(self, kern, hfac_s=0.1, ratio_hi=1.25, tmax=1e40, nlow=34):
        sq = kern["s"]; self.kern = kern
        self.nS, self.gS, self.xS, self.xgS = (arb(sq[k]) for k in ("normS", "gradS", "xS", "xgradS"))
        self.M4, self.M5 = arb(sq["M4"]), arb(sq["M5"])
        sm = s_moments(hfac_s); self.x2S, self.M6 = arb(sm[2]), arb(sm[6])
        D = S.sfacts(); k24 = self.M4/24
        nS, gS, xS, xgS, x2S = self.nS, self.gS, self.xS, self.xgS, self.x2S
        M4, M5, M6 = self.M4, self.M5, self.M6
        # crude forms (valid for all t > 0)
        self.C = dict(
            N0=PF.c(1 + nS), N1=PF.c(SQPI/2, Fr(-1, 2)) + PF.c(gS),
            M0=PF.c(SQPI*(1 + nS), Fr(1, 2)) + PF.c(xS), M1=PF.c(2 + xgS) + PF.c(SQPI*gS, Fr(1, 2)),
            M2s=PF.c(4*(1 + nS), 1) + PF.c(x2S),
            M2p=PF.c(3*SQPI*(1 + nS), Fr(1, 2)) + PF.c(4*xS) + PF.c(SQPI/2*x2S, Fr(-1, 2)),
            N2=PF.c(HESS0, -1) + PF.c(2*gS/SQPI, Fr(-1, 2)),
            M2=PF.c(HESS1 + 2*xgS/SQPI, Fr(-1, 2)) + PF.c(2*SQ2*gS))
        # Taylor forms (valid for all t > 0; 42 §1.4 and 49 §1.3)
        s24 = arb(24).sqrt()/24; s5 = (arb(120).sqrt() + arb(24).sqrt())/24; s8 = arb(8).sqrt()
        self.T = dict(
            N0=PF.c(k24*D["D4"], -2), N1=PF.c(k24*D["D5"], Fr(-5, 2)),
            M0=PF.c(k24*D["D4p"], Fr(-3, 2)) + PF.c(M5/24*D["D4"], -2),
            M1=PF.c(k24*D["D5p"], -2) + PF.c(M5/24*D["D5"], Fr(-5, 2)),
            M2s=PF.c(s24*M4*s8/2, -1) + PF.c(s24*2*M5*SQ2*arb(2)**arb(-1.5), Fr(-3, 2)) + PF.c(s24*M6/4, -2),
            M2p=PF.c(s5*M4*s8*arb(2)**arb(-1.5), Fr(-3, 2)) + PF.c(s5*2*M5*SQ2/4, -2) + PF.c(s5*M6*arb(2)**arb(-2.5), Fr(-5, 2)))
        # grid: t0*2^-n (crude/Taylor), table [t0,T], geometric beyond T (Taylor)
        rows = kern["rows"]; t0 = kern["args"]["t0"]; T = kern["args"]["T"]
        low = [t0*2.0**(-n) for n in range(nlow, 0, -1)]
        hi = []; t = T*ratio_hi
        while t < tmax: hi.append(t); t *= ratio_hi
        hi.append(tmax)
        self.tmin, self.tmax = low[0], tmax
        g = []
        for t in low: g.append(dict(t=t, src="c"))
        for r in rows: g.append(dict(t=r["t"], src="tab", r=r))
        for t in hi: g.append(dict(t=t, src="T"))
        # stored upper values at the grid points
        for i, p in enumerate(g):
            t = p["t"]; v = {}
            for k in ("N0", "N1", "M0", "M1", "M2s"):
                cand = [self.C[k].ev(t), self.T[k].ev(t)]
                if p["src"] == "tab" and k in p["r"]: cand.append(arb(p["r"][k]))
                v[k] = mn(*cand)
            if p["src"] == "tab":
                r = p["r"]
                v["M2s"] = mn(v["M2s"], arb(r["M0"])**(arb(2)/3)*arb(r["M4A"])**(arb(1)/3))
            p["v"] = v
        self.g = g
        # M2p at the grid: crude / Taylor / semigroup from the largest grid point <= t/2
        j = 0
        for i, p in enumerate(g):
            t = p["t"]; cand = [self.C["M2p"].ev(t), self.T["M2p"].ev(t)]
            while j + 1 < len(g) and g[j + 1]["t"] <= t/2: j += 1
            if g[j]["t"] <= t/2:
                q = g[j]["v"]; d = arb(t) - arb(g[j]["t"])
                cand.append(3*(PI*d).sqrt()*q["N0"] + 4*q["M0"] + (PI/d).sqrt()/2*q["M2s"])
            p["v"]["M2p"] = mn(*cand)
        # cells
        self.cells = []
        j = 0
        for i in range(len(g) - 1):
            a, b = g[i]["t"], g[i + 1]["t"]; A_, B_ = arb(a), arb(b); h = B_ - A_
            v = g[i]["v"]; c = dict(a=a, b=b)
            c["N0"], c["N1"] = v["N0"], v["N1"]
            for k, gro in (("M0", (PI*h).sqrt()*v["N0"]), ("M1", (PI*h).sqrt()*v["N1"]),
                           ("M2s", 4*h*v["N0"]), ("M2p", 4*h*v["N1"])):
                c[k] = mn(v[k] + gro, self.T[k].ev(a), self.C[k].ev(b))
            # semigroup base tau (grid point <= a/2), else crude at a/2
            while j + 1 < len(g) and g[j + 1]["t"] <= a/2: j += 1
            if g[j]["t"] <= a/2:
                tau = g[j]["t"]; q = g[j]["v"]
            else:
                tau = a/2; q = {k: self.C[k].ev(tau) for k in ("N0", "N1", "M0", "M1", "M2s", "M2p")}
            dmin = A_ - arb(tau); dmax = B_ - arb(tau)
            c.update(self.derived(q, dmin, dmax))
            self.cells.append(c)

    @staticmethod
    def derived(q, dmin, dmax):
        N0, N1, M0, M1, M2s, M2p = (q[k] for k in ("N0", "N1", "M0", "M1", "M2s", "M2p"))
        iD = 1/(PI*dmin).sqrt(); eD = 2/(E*dmin); rD = 2/dmin.sqrt()
        return dict(
            N2=2*N1*iD, M2=2*(SQ2*N1 + M1*iD),
            NL0=eD*N0, NL1=eD*N1, N21=N1*iD,
            ML0=rD*N0 + eD*M0, ML1=rD*N1 + eD*M1, M21=SQ2*N1 + M1*iD,
            M2L0=C6E*N0 + 2*rD*M0 + eD*M2s, M2L1=C6E*N1 + 2*rD*M1 + eD*M2p,
            M2_21=4*dmax.sqrt()*N1 + 2*SQ2*M1 + M2p*iD)

    def derived_pf(self, F):
        """same derived quantities as power forms, tau = delta = t/2, from the forms F (crude or Taylor)"""
        h = {k: F[k].half() for k in ("N0", "N1", "M0", "M1", "M2s", "M2p")}
        iD = PF.c(SQ2/SQPI, Fr(-1, 2)); eD = PF.c(4/E, -1); rD = PF.c(2*SQ2, Fr(-1, 2)); one = PF.c(1)
        N0, N1, M0, M1, M2s, M2p = (h[k] for k in ("N0", "N1", "M0", "M1", "M2s", "M2p"))
        return dict(
            N2=(N1*iD).sc(2), M2=N1.sc(2*SQ2) + (M1*iD).sc(2),
            NL0=eD*N0, NL1=eD*N1, N21=N1*iD,
            ML0=rD*N0 + eD*M0, ML1=rD*N1 + eD*M1, M21=N1.sc(SQ2) + M1*iD,
            M2L0=N0.sc(C6E) + (rD*M0).sc(2) + eD*M2s, M2L1=N1.sc(C6E) + (rD*M1).sc(2) + eD*M2p,
            M2_21=(N1.mt(Fr(1, 2))).sc(4/SQ2) + M1.sc(2*SQ2) + M2p*iD)

# ------------------------------------------------------------------ kernel functionals
# D in {"id", "grad", "hess"}: A-part moments (m0, m1, m2); dt-part (D L_p A) moments.
def amoms(c, D, p):
    if D == "id":   return (c["N0"], c["M0"], c["M2s"])
    if D == "grad": return (c["N1"], c["M1"], c["M2p"])
    if D == "hess": return (c["N2"], c["M2"], None)
def lmoms(c, D, p):
    if D == "id":   return (c["NL0"] + p*c["N1"], c["ML0"] + p*c["M1"], c["M2L0"] + p*c["M2p"])
    if D == "grad": return (c["NL1"] + p*c["N21"], c["ML1"] + p*c["M21"], c["M2L1"] + p*c["M2_21"])
    raise ValueError

def nz(x): return not (arb(x) == 0)

def comb(m, p, cand, ell):
    """coefficients X_j (j = 0,1,2) with  t^ell * [c0 m0B + c1 m1B + c2 m2B] = sum_j X_j t^{ell+j}  (shift pt):
    m1B <= m1 + pt m0,  m2B <= m2 + 2pt m1 + (pt)^2 m0"""
    c0, c1, c2 = (arb(x) for x in cand); m0, m1, m2 = m
    if nz(c2) and m2 is None: return None
    X0 = c0*m0 + c1*m1 + (c2*m2 if nz(c2) else arb(0))
    X1 = p*(c1*m0 + (2*c2*m1 if nz(c2) else arb(0)))
    X2 = (c2*p*p*m0 if nz(c2) else arb(0))
    return (X0, X1, X2)

def pint(X, ell, a, b):
    A_, B_ = arb(a), arb(b)
    return sum((X[j]*(B_**(ell + j + 1) - A_**(ell + j + 1))/(ell + j + 1) for j in range(3)), arb(0))
def pval(X, ell, t):
    t = arb(t); return sum((X[j]*t**(ell + j) for j in range(3)), arb(0))

def comb_pf(m, p, cand, ell):
    c0, c1, c2 = (arb(x) for x in cand); m0, m1, m2 = m
    if nz(c2) and m2 is None: return None
    f = m0.sc(c0) + m1.sc(c1)
    if nz(c1): f = f + m0.mt(1).sc(c1*p)
    if nz(c2): f = f + m2.sc(arb(c2)) + m1.mt(1).sc(2*arb(c2)*p) + m0.mt(2).sc(arb(c2)*p*p)
    return f.mt(ell)

class Functional:
    """|| Phi * int_0^inf e^{-ist} t^ell D A_t(z - p t e1) dt ||_1  with Phi <= min over candidates (c0 + c1|z| + c2|z|^2)"""
    def __init__(self, M, D, ell, p, cands):
        self.M, self.D, self.ell, self.p, self.cands = M, D, ell, arb(p), cands
        p = self.p; cells = M.cells
        U_int, U_val, dU_int = [], [], []
        for c in cells:
            best_i = None; best_v = None; best_d = None
            for cd in cands:
                X = comb(amoms(c, D, p), p, cd, ell)
                if X is None: continue
                vi = pint(X, ell, c["a"], c["b"]); vv = pval(X, ell, c["a"])
                best_i = mn(best_i, vi) if best_i is not None else vi
                best_v = mn(best_v, vv) if best_v is not None else vv
                if D != "hess":
                    Y = comb(lmoms(c, D, p), p, cd, ell)
                    if Y is None: continue
                    di = pint(Y, ell, c["a"], c["b"])
                    if ell: di += pint(X, ell - 1, c["a"], c["b"])
                    best_d = mn(best_d, di) if best_d is not None else di
            U_int.append(best_i); U_val.append(best_v); dU_int.append(best_d)
        # [0, tmin]: crude forms
        F = {k: M.C[k] for k in ("N0", "N1", "M0", "M1", "M2s", "M2p", "N2", "M2")}
        mom = {"id": (F["N0"], F["M0"], F["M2s"]), "grad": (F["N1"], F["M1"], F["M2p"]), "hess": (F["N2"], F["M2"], None)}[D]
        head = None
        for cd in cands:
            f = comb_pf(mom, p, cd, ell)
            if f is None: continue
            v = f.integ(0, M.tmin)
            if v is not None: head = mn(head, v) if head is not None else v
        # [tmax, inf): Taylor forms (+ derived with tau = t/2)
        Fh = dict(M.T); Fh.update(M.derived_pf(M.T))
        momT = {"id": (Fh["N0"], Fh["M0"], Fh["M2s"]), "grad": (Fh["N1"], Fh["M1"], Fh["M2p"]), "hess": (Fh["N2"], Fh["M2"], None)}[D]
        tail = None; dtail = None
        for cd in cands:
            f = comb_pf(momT, p, cd, ell)
            if f is None: continue
            v = f.integ(M.tmax, INF)
            if v is not None: tail = mn(tail, v) if tail is not None else v
            if D != "hess":
                if D == "id": lm = (Fh["NL0"] + Fh["N1"].sc(p), Fh["ML0"] + Fh["M1"].sc(p), Fh["M2L0"] + Fh["M2p"].sc(p))
                else: lm = (Fh["NL1"] + Fh["N21"].sc(p), Fh["ML1"] + Fh["M21"].sc(p), Fh["M2L1"] + Fh["M2_21"].sc(p))
                g_ = comb_pf(lm, p, cd, ell)
                if g_ is None: continue
                if ell: g_ = g_ + f.mt(-1)
                w = g_.integ(M.tmax, INF)
                if w is not None: dtail = mn(dtail, w) if dtail is not None else w
        if head is None or tail is None: raise RuntimeError("functional diverges (head/tail): %s %d %s" % (D, ell, cands))
        self.head, self.tail, self.dtail = head, tail, dtail
        # prefix / suffix
        n = len(cells); P = [head]
        for i in range(n): P.append(P[-1] + U_int[i])
        self.P = P                                          # P[i] = int_0^{a_i}
        self.total = P[-1] + tail                            # s = 0 (s-uniform) value
        if D != "hess" and dtail is not None and all(x is not None for x in dU_int):
            Q = [None]*(n + 1); Q[n] = dtail
            for i in range(n - 1, -1, -1): Q[i] = Q[i + 1] + dU_int[i]
            self.Q = Q
        else:
            self.Q = None
        self.U_val = U_val

    def at_s(self, s):
        """rigorous upper bound, valid for this |s| (and every |s'| >= |s|); min over tau in the grid of the IBP bound"""
        best = self.total
        if s == 0 or self.Q is None: return best, None
        sa = arb(s); bt = None
        for i in range(len(self.M.cells)):
            v = self.P[i] + (self.U_val[i] + self.Q[i])/sa
            if v.upper() < best.upper(): best = v; bt = self.M.cells[i]["a"]
        return best, bt

# ------------------------------------------------------------------ large-s asymptotics of sqrt(s) * f_{1,2}(p, s)
def sqrt_s_sup_large(M, D, cand, p, smax, c):
    """sup_{s >= smax} sqrt(s) * [IBP bound with tau = c/s <= tmin, crude forms on [0, tmin] + exact Q(tmin)];
    returns an arb upper bound, or None if not bounded / conditions fail (49 §2.3)."""
    p = arb(p); F = M.C; Fd = M.derived_pf(M.C)
    mom = (F["N1"], F["M1"], F["M2p"])
    lm = (Fd["NL1"] + Fd["N21"].sc(p), Fd["ML1"] + Fd["M21"].sc(p), Fd["M2L1"] + Fd["M2_21"].sc(p))
    f = comb_pf(mom, p, cand, 0); g_ = comb_pf(lm, p, cand, 0)
    Qt = Functional(M, D, 0, p, [cand]).Q[0]            # exact int_{tmin}^inf of the dt-part
    tmin = arb(M.tmin); cA = arb(c); sM = arb(smax)
    if (cA/sM).upper() > tmin.lower(): return None
    tot = arb(0)
    # sqrt(s) * int_0^{c/s} f = sum c_e (c/s)^{e+1}/(e+1) * sqrt(s)
    for e, co in f.d.items():
        if e <= -1: return None
        ex = Fr(1, 2) - (e + 1)                          # power of s
        term = co*cA**(arb(e.numerator)/e.denominator + 1)/(arb(e.numerator)/e.denominator + 1)
        if ex > 0: return None
        tot += term*sM**(arb(ex.numerator)/ex.denominator)
    # s^{-1/2} * f(c/s)
    for e, co in f.d.items():
        ex = -e - Fr(1, 2)
        if ex > 0: return None
        tot += co*cA**(arb(e.numerator)/e.denominator)*sM**(arb(ex.numerator)/ex.denominator)
    # s^{-1/2} * int_{c/s}^{tmin} g
    for e, co in g_.d.items():
        ef = arb(e.numerator)/e.denominator
        if e == -1:
            # s^{-1/2} ln(tmin s/c): decreasing for s >= c e^2/tmin
            if (cA*E*E/tmin).upper() > sM.lower(): return None
            tot += co*(tmin*sM/cA).log()/sM.sqrt()
        elif e < -1:
            ex = -(e + 1) - Fr(1, 2)                     # (c/s)^{e+1}/|e+1| * s^{-1/2}
            if ex > 0: return None
            tot += co*cA**(ef + 1)/(-(ef + 1))*sM**(arb(ex.numerator)/ex.denominator)
        else:
            tot += co*tmin**(ef + 1)/(ef + 1)/sM.sqrt()
    tot += Qt/sM.sqrt()
    return tot

# ------------------------------------------------------------------ rows
_CACHE = {}
def FN(M, D, ell, p, cands):
    key = (id(M), D, ell, repr(p), tuple(tuple(arb(x).mid().str(20) for x in c) for c in cands))
    if key not in _CACHE: _CACHE[key] = Functional(M, D, ell, p, cands)
    return _CACHE[key]

def rows(inp, M, rho=None, Lam=None, verbose=False, e_row=True, kmax_grid=None):
    nu, Om = arb(repr(inp["nu"])), arb(repr(inp["Omega"]))
    Lam = arb(repr(Lam if Lam is not None else inp["Lambda"])); rho = arb(repr(rho if rho is not None else inp["rho_loc"]))
    diam = arb(repr(inp["diam"]))
    G, C0l, Col, C0g, Cog = (arb(repr(inp[x])) for x in ("G_loc", "C0_loc", "Cosc_loc", "C0_glob", "Cosc_glob"))
    al = arb(repr(inp["alpha"]))
    p = C0l/(nu*Lam); pf = float(p.upper())
    wl = 1 + arb(1.5)*rho; wd = 1 + arb(1.5)*diam; a = 1/rho + arb(1.5)
    o = dict(Lambda=Lam, rho=rho, p=p)
    # s-uniform constants (s = 0 covers every s: the bound at s = 0 is the triangle bound)
    f0 = FN(M, "id", 0, pf, [(1, 0, 0)]).total
    Fg = FN(M, "grad", 0, pf, [(1, 0, 0)]); f1 = Fg.total
    F2 = FN(M, "grad", 0, pf, [(0, 1, 0)]); f2 = F2.total
    bV = FN(M, "grad", 1, pf, [(1, 0, 0)]).total
    o.update(f0=f0, f1=f1, f2=f2, bV=bV)
    # sup-W row (42 §3.1)
    q_mean = G*wl*f2/(nu*Lam**2); q_osc = Col*(f1 + arb(1.5)*f2/Lam)/(nu*Lam); q_out = (2*C0g + Cog)*a*f2/(nu*Lam**2)
    q_sup = q_mean + q_osc + q_out
    o.update(q_sup=q_sup, q_sup_mean=q_mean, q_sup_osc=q_osc, q_sup_outer=q_out)
    # b-row inner (42 §3.2)
    b_in = wl*wl*(G*(f2 + f0)/(nu*Lam**2) + 2*G*C0l*bV/(nu*nu*Lam**3) + Col*f1/(nu*Lam) + G*Col*bV/(nu*nu*Lam**3))
    # b-row outer (49 §3): weight w^2 <= min(a^2|z|^2, a w_d |z|, w_d^2), scaled
    cw = [(0, 0, a*a/(Lam*Lam)), (0, a*wd/Lam, 0), (wd*wd, 0, 0)]
    # k != 0 only: s >= s1 = Omega/(nu Lam^2); at_s(s1) = min(s-uniform triangle, IBP bound), valid for all |s| >= s1
    s1 = float((Om/(nu*Lam**2)).lower())
    Zg = FN(M, "grad", 0, pf, cw).at_s(s1)[0]
    ZK = FN(M, "id", 0, pf, cw).at_s(s1)[0]
    ZV = FN(M, "grad", 1, pf, cw).at_s(s1)[0]
    b_out_g = (2*C0g + Cog)*Zg/(nu*Lam); b_out_K = G*ZK/(nu*Lam**2); b_out_V = G*(2*C0g + Cog)*ZV/(nu*nu*Lam**3)
    b_out = b_out_g + b_out_K + b_out_V
    o.update(b_in=b_in, b_out=b_out, b_out_grad=b_out_g, b_out_K=b_out_K, b_out_V=b_out_V, q_b=b_in + b_out, Zg=Zg, ZK=ZK, ZV=ZV)
    # Hoelder k != 0 (42 §3.3, interpolation)
    o["q_hol_k"] = (2*q_sup)**(1 - al)*(arb(1.71)*q_sup + o["q_b"])**al
    # k = 0 Hoelder (49 §4): (R w)_0 = R^(0) (mean drift on w_0) + R^osc (U_j w_{-j}).
    #  R^(0): DIRECT Hoelder transfer (L1 kernels act on C^alpha), inputs e0-Hoelder h0 and e0-sup;
    #  R^osc: interpolation, its gradient through the b-slot (kernel grad K, not hess K).
    Fw = f1/(nu*Lam) + arb(1.5)*f2/(nu*Lam**2)                  # || w grad K_x ||_1
    Yin = FN(M, "hess", 1, pf, [(0, 1, 0), (Lam*rho, 0, 0)]).total     # int t min(|z|, Lam rho)|hess B_t|
    Yout = FN(M, "hess", 1, pf, [(0, a/Lam, 0), (wd, 0, 0)]).total     # int t min(a|z|/Lam, w_d)|hess B_t|
    YV = FN(M, "grad", 1, pf, [(1, arb(1.5)/Lam, 0), (wd, 0, 0)]).total
    cH = (G*wl + 2*C0g*a)*f2/(nu*Lam**2)                                        # coefficient of h0 = e0-Hoelder input
    zal = f1**al*f2**(1 - al)/(nu*Lam**(2 - al))                                # || |z|^{1-alpha} grad K_x || (Hoelder ineq.)
    Tb_S = 2*G*wl*zal + (4*C0g)**(1 - al)*(2*G)**al*a*f2/(nu*Lam**2)
    Ta_dir = G*(G*wl*Yin/(nu*nu*Lam**3) + 2*C0g*Yout/(nu*nu*Lam**2))
    Ta_int = arb(2)**(1 - al)*(G*wl*f2/(nu*Lam**2) + 2*C0g*a*f2/(nu*Lam**2))**(1 - al)*(Ta_dir/G)**al*G**al
    Ta = mn(Ta_dir, Ta_int)
    q_sup0 = (G*wl + 2*C0g*a)*f2/(nu*Lam**2)                                     # mean part of the sup row
    cS = Tb_S + Ta + arb(1.71)*q_sup0                                            # coefficient of e0-sup input
    qo_sup = Col*Fw + Cog*a*f2/(nu*Lam**2)
    qo_grad = Col*Fw + Cog*a*f2/(nu*Lam**2) + G*Cog*YV/(nu*nu*Lam**3)
    qo_hol = (2*qo_sup)**(1 - al)*(arb(1.71)*qo_sup + qo_grad)**al
    o.update(Yin=Yin, Yout=Yout, YV=YV, hol0_cH=cH, hol0_cS=cS, hol0_Ta=Ta, hol0_osc=qo_hol, q_hol0=cH + cS + qo_hol)
    # e-row (49 §5): e <= C_BS * sup_k sqrt(k) q_sup(k)  [d1/2 route]; s_k = Omega k/(nu Lam^2)
    if e_row:
        sk1 = Om/(nu*Lam**2)
        F1s = Fg; F2s = F2
        best = arb(0); kk = 1.0; ratio = 1.04; worst = None
        cA = 2.6
        kmax = kmax_grid or 1.1*cA*math.e**2/(M.tmin*float(sk1.lower()))
        KGP = inp.get("K_GP")                # Lemma ST is used only for |k| < K_GP (19 GP above); None = all k
        if KGP is not None: kmax = float(KGP)
        while kk < kmax:
            k_lo, k_hi = math.floor(kk), math.floor(kk*ratio) + 1
            s_lo = float((sk1*k_lo).lower())
            f1s, _ = F1s.at_s(s_lo); f2s, _ = F2s.at_s(s_lo)
            q = G*wl*f2s/(nu*Lam**2) + Col*(f1s + arb(1.5)*f2s/Lam)/(nu*Lam) + (2*C0g + Cog)*a*f2s/(nu*Lam**2)
            v = arb(k_hi).sqrt()*q
            if v.upper() > best.upper(): best = v; worst = (k_lo, k_hi, s_lo)
            kk = k_hi
        # k >= kmax: sqrt(k) q(k) = [G wl + (2C0g+Cog)a] sqrt(s) f2 /(Lam sqrt(nu Om)) + Col (sqrt(s) f1 + 1.5 sqrt(s) f2/Lam)/sqrt(nu Om)
        smax = float((sk1*kmax).lower())
        if KGP is not None:
            o.update(e_row_per_CBS=best, e_worst=worst, e_asym="n/a (k < K_GP)")
            return o
        A1 = sqrt_s_sup_large(M, "grad", (1, 0, 0), p, smax, cA)
        A2 = sqrt_s_sup_large(M, "grad", (0, 1, 0), p, smax, cA)
        if A1 is None or A2 is None: asym = None
        else:
            asym = ((G*wl + (2*C0g + Cog)*a)*A2/Lam + Col*(A1 + arb(1.5)*A2/Lam))/(nu*Om).sqrt()
            if asym.upper() > best.upper(): best = asym
        o.update(e_row_per_CBS=best, e_worst=worst, e_asym=asym, sqrt_s_f1_asym=A1, sqrt_s_f2_asym=A2)
    return o

def fmt(o):
    out = []
    for k, v in o.items():
        if isinstance(v, arb): out.append("%-16s <= %s" % (k, v.upper().str(5, radius=False)))
        elif isinstance(v, tuple) and v and isinstance(v[0], arb): out.append("%-16s <= (%s)" % (k, ", ".join(x.upper().str(4, radius=False) for x in v)))
        else: out.append("%-16s %s" % (k, v))
    return "\n".join(out)

if __name__ == "__main__":
    inp = json.load(open(sys.argv[1]))
    kp = sys.argv[sys.argv.index("--kern") + 1] if "--kern" in sys.argv else "st_arb_sandbox.json"
    t = time.time(); M = Model(json.load(open(kp)))
    print("# model: %d cells, tmin %.2g, tmax %.2g; ||y|^2 s|| <= %s, M6 <= %s  (%.1fs)"
          % (len(M.cells), M.tmin, M.tmax, M.x2S.upper().str(6, radius=False), M.M6.upper().str(6, radius=False), time.time() - t))
    if "--scan" in sys.argv:
        for L in (117, 220, 300, 500, 700, 1000, 1500, 2000, 3000):
            best = None
            for r in (0.05, 0.1, 0.15, 0.2, 0.3, 0.5, 0.7, 1.0, 1.5):
                o = rows(inp, M, rho=r, Lam=L, e_row=False)
                if best is None or up(o["q_b"]) < up(best["q_b"]): best = o
            o = best
            bs = min((rows(inp, M, rho=r, Lam=L, e_row=False) for r in (0.1, 0.2, 0.3, 0.5, 0.7, 1.0, 1.5)), key=lambda o: up(o["q_sup"]))
            bh = min((rows(inp, M, rho=r, Lam=L, e_row=False) for r in (0.1, 0.2, 0.3, 0.5, 0.7, 1.0, 1.5)), key=lambda o: up(o["q_hol0"]))
            print("Lam %5d | q_sup %.4f (rho %.1f) | q_b %.4f rho %.2f (in %.4f out %.4f [g %.1e K %.1e V %.1e]) q_hol_k %.3f | q_hol0 %.4f rho %.1f (cH %.4f cS %.4f osc %.4f)"
                  % (L, up(bs["q_sup"]), float(bs["rho"].mid()), up(o["q_b"]), float(o["rho"].mid()), up(o["b_in"]), up(o["b_out"]),
                     up(o["b_out_grad"]), up(o["b_out_K"]), up(o["b_out_V"]), up(o["q_hol_k"]),
                     up(bh["q_hol0"]), float(bh["rho"].mid()), up(bh["hol0_cH"]), up(bh["hol0_cS"]), up(bh["hol0_osc"])), flush=True)
    else:
        o = rows(inp, M)
        print(fmt(o))
    print("# wall %.1fs" % (time.time() - t))
