# 314 = 307's ag307.py with (1) the H->w transfer re-derived (transfer314, independent constants) and (2) all eta > 60 tails ENCLOSED.
# 307 route (a): rigorous (python-flint arb) level-3 AG row in the r8c weight.
# Run: OMP_NUM_THREADS=1 PPL_NU=0.03076923076923077 PPL_D=1.47 R0V=300 python3 ag314.py [NP]  (CMP307=0 skips the 307 transfer comparison)      (NP = top Galerkin mode)
#
# Bound (307 sec 2).  phi odd flux-free, psi = L phi, w = Lk = psi - eps K psi, f = eps L T~ phi + eps Z phi.
# Components of psi: P1 = d^-1 psi, P2 = int_0 d^-1 psi, fp = phi', f0 = phi, f1 = d^-1 phi, f2 = int_0 d^-1 phi.
#   (P)   <Lf,w>_w = -<f',w'>_w + <2s f',w>_tail + <f,w>_w
#   (D)   f' = eps Gt w' + eps (mS psi + A_R psi + rho psi),     Gt = G/(1-eps G)          [sympy-exact: symchk.py]
#         mS = 3G'(1 + eps Gt);  A_R = sum_{k != psi} (F1[k] + eps G K1[k]) comp_k;  rho = eps^2 G^2/(1-eps G) K1_R
#   (S)   -eps int Gt w'^2 - eps int mS psi w'  <=  (eps/4) sup(mS^2/Gt) ||psi||^2                (pointwise square)
#   (I)   -<A_R psi, w'>_w = <V psi, w>_w - <2s A_R psi, w>_tail,  V = (d + eta/2) A_R              (IBP, e^{2m} is C^0)
#   =>    <Lf,w> <= {(eps/4) sigS kap^2 + eps cFV kap}/g Q + eps^3/(1-eps) c_rho kap iw cw Q + tails,
#         FV := F + V (F psi := f/eps),  kap: ||psi|| <= kap ||w||,  Q(w) >= g ||w||^2,  ||w'||^2 <= (1+1/g) Q.
# Operator norms ||O||_{w->w} (odd flux-free class): H-weight Hermite Galerkin (exact Gaussian integrals) + structured
# Q-block (multiplier, d^-1 and phi' pieces in the block, the rest linear), then the r8c-C2 exact-core transfer sqrt(c_H^2 + D^2).
import os, sys, io, contextlib, types, time
from fractions import Fraction as Fr
import numpy as np
import sympy as sp
from flint import arb, arb_poly, arb_mat, ctx
t0 = time.time()
ctx.prec = 300
M = types.ModuleType('r8c'); M.__file__ = '/root/cyl/prod/re65/agrp_r8c_Dint.py'
src = open(M.__file__).read().replace('R0 = arb(200)', 'R0 = arb(_os.environ.get("R0V","300"))')
_argv = sys.argv; sys.argv = [sys.argv[0]]
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src, M.__file__, 'exec'), M.__dict__)
sys.argv = _argv
NP = int(sys.argv[1]) if len(sys.argv) > 1 else 61
ctx.prec = 300
o = M.config('0.98', 7, verbose=False)
g = arb(o['g'].lower()); R = o['R']; c_ = o['c']; e0 = M.e0; JR = o['JR']; J2R = o['J2R']
Dp = o['Dparts']; beta = arb(Dp['beta'].upper()); kst = arb(Dp['kap'].upper()); ub = arb(Dp['ub'].upper())
pi = arb.pi(); spi = pi.sqrt(); half = arb(1)/2; s2 = arb(2).sqrt(); is2 = 1/s2
up = lambda x: float(arb(x.upper()).mid())
s1g = (1/g + 1/g**2).sqrt(); cw = (1 + 1/g).sqrt(); iw = 1/g.sqrt()
nG1H = M.Hh(M.G1)
psib = 1 + beta*nG1H; ubd = s1g*psib; sJR = JR.sqrt()
Fm = lambda t: ((t/2)*(t*t - 16*c_).sqrt() - 8*c_*(t + (t*t - 16*c_).sqrt()).log())/4
FR = Fm(R)
wex = lambda z: (2*(R*R/8 + (z*z - R*R)/8 - (Fm(z) - FR))).exp()           # exact r8c weight on eta >= R
J0 = M.Gm(R) + JR
s_ = lambda z: (z*z/16 - c_).sqrt()
K2 = (-(R*R)/8).exp()*R**(arb(3)/2)*2/((4*c_ - 3)*(4*c_ - 1).sqrt())   # int_R^inf sqrt(J(t)) dt, w(t) >= e^{R^2/4}(t/R)^{4c}
# ---------------- operator tables (eta variable; multiplier = poly(eta) e^{-b eta^2}) ----------------
e = sp.symbols('eta', real=True)
Gs = sp.exp(-e**2/4); Gd = [sp.expand(sp.simplify(sp.diff(Gs, e, j)/Gs)) for j in range(5)]
COMP = ['psi', 'P1', 'P2', 'fp', 'f0', 'f1', 'f2']
R12 = sp.Rational(1, 2)
F1t = {'psi': 3*Gd[1], 'P1': -Gd[2], 'P2': -Gd[3], 'fp': 2*Gd[2] - e*Gd[1] - Gd[0], 'f0': -(4*Gd[1] + 2*Gd[3]), 'f1': -(2*Gd[4] + Gd[2])}
K1t = {'psi': 3*Gd[1], 'P1': -Gd[2], 'P2': -Gd[3], 'fp': 2*Gd[2] - e*Gd[1] - R12*Gd[0], 'f0': -(sp.Rational(5, 2)*Gd[1] + 2*Gd[3]),
       'f1': -(2*Gd[4] - R12*Gd[2]), 'f2': R12*Gd[3]}
Ft = {'psi': Gd[0], 'P2': -Gd[2], 'fp': 2*Gd[1], 'f0': -Gd[0], 'f1': -2*Gd[3] - Gd[1]}
Kt = {'psi': Gd[0], 'P2': -Gd[2], 'fp': 2*Gd[1], 'f0': -R12*Gd[0], 'f1': -2*Gd[3], 'f2': R12*Gd[2]}
DCOMP = {'P1': {'psi': 1}, 'P2': {'P1': 1}, 'fp': {'psi': 1, 'fp': -e/2, 'f0': -1}, 'f0': {'fp': 1}, 'f1': {'f0': 1}, 'f2': {'f1': 1}}
# part = (coef arb, comp, poly sympy, b Fraction)
def op(table, b, coef=None, skip=()):
    return [(coef if coef is not None else arb(1), k, sp.expand(v), Fr(b)) for k, v in table.items() if v != 0 and k not in skip]
def Vop(parts):   # V = (d + eta/2) applied to sum coef poly e^{-b eta^2} comp_k
    out = []
    for (cf, k, pe, b) in parts:
        bb = sp.Rational(b.numerator, b.denominator)
        out.append((cf, k, sp.expand(sp.diff(pe, e) - 2*bb*e*pe + e/2*pe), b))
        for kk, m in DCOMP[k].items(): out.append((cf, kk, sp.expand(pe*m), b))
    return out
AR0 = op(F1t, '1/4', skip=('psi',)); AR1 = op(K1t, '1/2', e0, skip=('psi',))
OPS = {
 'FV0': op(Ft, '1/4') + Vop(AR0),                     # eps = 0 end of the affine family F + V(eps)
 'FVe': op(Ft, '1/4') + Vop(AR0) + Vop(AR1),          # eps = eps0
 'K':   op(Kt, '1/4'),
 'rho': op(K1t, '3/4', skip=('psi',)),                # G^2 K1_R
}
def poly_x(pe):
    P = sp.Poly(pe, e); co = [arb(0)]*(P.degree()+1)
    for (k,), cf in P.terms():
        q = sp.Rational(cf); co[k] = arb(q.p)/arb(q.q)*s2**k
    return arb_poly(co)
def mult_fun(parts, comp, absval=False):
    ps = [(cf, sp.Poly(pe, e), b) for (cf, k, pe, b) in parts if k == comp]
    if not ps: return None
    cs = [(cf, [(arb(sp.Rational(c).p)/arb(sp.Rational(c).q), k) for (k,), c in P.terms()], arb(b.numerator)/arb(b.denominator)) for cf, P, b in ps]
    def f(z):
        s = 0*z
        for cf, terms, b in cs:
            pv = 0*z
            for c, k in terms: pv = pv + c*z**k
            t = cf*pv*(-b*z*z).exp()
            s = s + (abs(t) if absval else t)
        return s
    return f
def supabs(f, a, b, n):
    a, b = arb(a), arb(b); s = arb(0)
    for i in range(n):
        x0 = a + (b-a)*i/n; x1 = a + (b-a)*(i+1)/n
        v = abs(f(arb((x0+x1).mid()/2, ((x1-x0)/2).mid()*1.000001 + 1e-30)))
        if v.upper() > s.upper(): s = arb(v.upper())
    return s
# ---------------- 314 (2): RIGOROUS tails beyond eta = 60 (replaces 307's asserted TINY < 1e-30) ----------------
# Env = an upper-bound function u(eta) = sum_i A_i eta^{d_i} e^{-b_i eta^2} (A_i >= 0) valid for eta >= 1.  Every multiplier lambda in
# this file is built from arb constants, z, +, -, *, z**k, abs, exp(-c z^2) and sqrt; evaluating the SAME lambda on an Env yields an
# upper bound of |f| (|f + g| <= u_f + u_g, |fg| <= u_f u_g, sqrt(sum) <= sum sqrt, exp only on an exact monomial -c z^2, c > 0).
# Lemma T1: if b > 0 and T^2 >= d/(2b), eta^d e^{-b eta^2} is decreasing on [T, inf)  =>  sup_{[T,inf)} u <= sum A T^d e^{-b T^2}.
# Lemma T2: if beta := b - 1/4 > 0 and 2 beta T^2 > d, log(eta^d e^{-beta eta^2}) is concave with slope <= d/T - 2 beta T < 0 on [T, inf), so
#           int_T^inf eta^d e^{-beta eta^2} <= T^d e^{-beta T^2}/(2 beta T - d/T).   Used with w <= e^{eta^2/4} on the tail (Lemma T3, checked below).
class Env:
    def __init__(s, t=(), mono=None): s.t = list(t); s.mono = mono          # t: [(A arb >= 0, d, b arb)], mono: (c arb, k) exact c z^k
    @staticmethod
    def _c(o): return o if isinstance(o, Env) else Env([(abs(arb(o)), 0, arb(0))], (arb(o), 0))
    def __add__(s, o): o = Env._c(o); return Env(s.t + o.t)
    __radd__ = __add__
    def __sub__(s, o): return s + o
    def __rsub__(s, o): return s + o
    def __neg__(s): return Env(s.t, (-s.mono[0], s.mono[1]) if s.mono else None)
    def __mul__(s, o):
        o = Env._c(o)
        mono = (s.mono[0]*o.mono[0], s.mono[1] + o.mono[1]) if (s.mono and o.mono) else None
        return Env([(A1*A2, d1 + d2, b1 + b2) for (A1, d1, b1) in s.t for (A2, d2, b2) in o.t], mono)
    __rmul__ = __mul__
    def __truediv__(s, o): return s*(1/arb(o))
    def __pow__(s, k):
        r = Env._c(1)
        for _ in range(k): r = r*s
        return r
    def __abs__(s): return Env(s.t)
    def exp(s):
        assert s.mono and s.mono[1] == 2 and s.mono[0].upper() < 0, 'Env.exp: only exp(-c eta^2)'
        return Env([(arb(1), 0, arb((-s.mono[0]).lower()))])
    def sqrt(s): return Env([(A.sqrt(), arb(d)/2, b/2) for (A, d, b) in s.t])
    def sup(s, T):
        T = arb(T); tot = arb(0)
        for A, d, b in s.t:
            d = arb(d)
            if A.upper() == 0: continue
            if d.upper() == 0 and b.upper() == 0: tot += A; continue
            assert b.lower() > 0 and (T*T*2*b - d).lower() >= 0, ('Env.sup: not decreasing', d, b)
            tot += A*T**d*(-b*T*T).exp()
        return arb(tot.upper())
    def tailint(s, T):    # >= int_T^inf u(eta) e^{eta^2/4} d eta
        T = arb(T); tot = arb(0)
        for A, d, b in s.t:
            d = arb(d); be = b - arb(1)/4
            if A.upper() == 0: continue
            assert be.lower() > 0 and (2*be*T*T - d).lower() > 0, ('Env.tailint', d, b)
            tot += A*T**d*(-be*T*T).exp()/(2*be*T - d/T)
        return arb(tot.upper())
ZE = Env([(arb(1), 1, arb(0))], (arb(1), 1))
ETA_T = 60
TAILS = {}
def supR(f, a=0, b=60, n=6000, tail_f=None):
    """sup_{[a, inf)} |f|: interval cells on [a, 60] + Env tail on [60, inf) (tail_f: optional explicit majorant lambda)."""
    tl = (tail_f or f)(ZE).sup(ETA_T); TAILS['sup_max'] = tl if tl.upper() > TAILS.get('sup_max', arb(0)).upper() else TAILS.get('sup_max', arb(0))
    return supabs(f, a, b, n) + tl
# Lemma T3 (w <= e^{eta^2/4} on eta >= R): 2m = eta^2/4 - 2(Fm(eta) - Fm(R)) with Fm' = (eta^2/16 - c)^{1/2} >= 0 (sympy check):
_t, _c = sp.symbols('t c', positive=True)
_Fm = ((_t/2)*sp.sqrt(_t**2 - 16*_c) - 8*_c*sp.log(_t + sp.sqrt(_t**2 - 16*_c)))/4
assert all(abs(float((sp.diff(_Fm, _t) - sp.sqrt(_t**2/16 - _c)).subs({_t: tv, _c: sp.Rational(173, 100)}))) < 1e-12 for tv in (7, 9.5, 30, 200)), 'Lemma T3'
assert sp.simplify(sp.diff(_Fm, _t)**2 - (_t**2/16 - _c)) == 0, 'Lemma T3 (exact)'
# ---------------- Hermite machinery (agrp_phi conventions: x = eta/sqrt2, phi_n = d^n G = c_n He_n(x) e^{-x^2/2}) ----------------
NN = NP + 14
X = arb_poly([0, 1]); He = [arb_poly([1]), X]
for n in range(1, NN + 6): He.append(X*He[n] - n*He[n-1])
cH = [(-is2)**n for n in range(NN + 7)]
GH = [(k + half).gamma() for k in range(4*NN + 80)]
def gint(p, a):
    co = p.coeffs(); s = arb(0)
    for k in range(0, len(co), 2): s += co[k]*GH[k//2]/a**(k//2 + half)
    return s
nrm2 = [s2*arb(2)**(-n)*arb(n).fac()*(2*pi).sqrt() for n in range(NN + 6)]
def P(n): return cH[n]*He[n]
def A_(fr): return arb(fr.numerator)/arb(fr.denominator)
def merge(terms):   # terms: (poly, a Fraction) -> merged by exponent
    d = {}
    for p, a in terms: d[a] = d[a] + p if a in d else p
    return [(p, a) for a, p in d.items()]
def ip(F, H):
    s = arb(0)
    for (p, a) in F:
        for (q, b) in H: s += s2*gint(p*q, A_(a + b) - half)
    return s
def comp_fun(n, comp):
    lam = arb(n - 1)/2
    return {'psi': (P(n), 1), 'P1': (P(n-1), 1), 'P2': (P(n-2), 1), 'fp': (P(n+1), -1/lam),
            'f0': (P(n), -1/lam), 'f1': (P(n-1), -1/lam), 'f2': (P(n-2), -1/lam)}[comp]
PX = {}
def px(pe):
    k = str(pe)
    if k not in PX: PX[k] = poly_x(pe)
    return PX[k]
def col(parts, n):
    out = []
    for (cf, k, pe, b) in parts:
        pc, sc = comp_fun(n, k)
        out.append((px(pe)*pc*(cf*sc), 2*b + Fr(1, 2)))
    return merge(out)
def lmax_up(Mx):
    n_ = Mx.nrows()
    Mf = np.array([[float(Mx[i, j].mid()) for j in range(n_)] for i in range(n_)])
    ev = float(np.linalg.eigvalsh((Mf + Mf.T)/2)[-1])
    for fac in (1e-12, 1e-9, 1e-6, 1e-3):
        mu = arb(ev + fac*max(1.0, abs(ev)))
        Rr = [[(mu if i == j else 0) - Mx[i, j] for j in range(n_)] for i in range(n_)]
        ok = True
        for k in range(n_):
            if not Rr[k][k] > 0: ok = False; break
            for i in range(k+1, n_):
                f = Rr[i][k]/Rr[k][k]
                for j in range(k+1, n_): Rr[i][j] -= f*Rr[k][j]
        if ok: return mu
    raise RuntimeError('lambda_max certificate failed')
IDX = list(range(3, NP + 1, 2)); N = len(IDX); nQ = NP + 2; lamQ = arb(nQ - 1)/2
# For q = sum_{n >= nQ, odd} a_n e_n, comp_k(q) = sum a_n gam_{k,n} e_{n+s_k} with |gam_{k,n}| <= rho_k (ratios decreasing in n):
SH = {'psi': 0, 'P1': -1, 'P2': -2, 'fp': 1, 'f0': 0, 'f1': -1, 'f2': -2}
QR = {'psi': arb(1), 'P1': (arb(2)/nQ).sqrt(), 'P2': (arb(4)/(nQ*(nQ-1))).sqrt(), 'fp': (arb(nQ+1)/2).sqrt()/lamQ,
      'f0': 1/lamQ, 'f1': (arb(2)/nQ).sqrt()/lamQ, 'f2': (arb(4)/(nQ*(nQ-1))).sqrt()/lamQ}
def dparts(parts, comp):   # derivative (in eta) of the multiplier of `comp`
    out = []
    for (cf, k, pe, b) in parts:
        if k != comp: continue
        bb = sp.Rational(b.numerator, b.denominator)
        out.append((cf, k, sp.expand(sp.diff(pe, e) - 2*bb*e*pe), b))
    return out
def certH(name, parts):
    cols = [col(parts, n) for n in IDX]
    nrs = [nrm2[n].sqrt() for n in IDX]
    A = arb_mat(N, N)
    for i in range(N):
        for j in range(i, N):
            A[i, j] = ip(cols[i], cols[j])/(nrs[i]*nrs[j]); A[j, i] = A[i, j]
    # P-Q cross term:  |<O p, O q>| <= sum_k rho_k ||Pi_k (m_k O p)|| ||q||   (O q = sum_k m_k comp_k(q); comp_k(q) lives on modes >= nQ + s_k)
    Bt = arb_mat(N, N); rs = arb(0)
    for k in COMP:
        mk = [(cf, kk, pe, b) for (cf, kk, pe, b) in parts if kk == k]
        if not mk: continue
        V = [merge([(px(pe)*p*cf, a + 2*b) for (cf, kk, pe, b) in mk for (p, a) in cl]) for cl in cols]
        low = list(range(0, nQ + SH[k]))
        pr = [[ip(V[i], [(P(m), Fr(1, 2))])/nrm2[m].sqrt() for m in low] for i in range(N)]
        Bk = arb_mat(N, N)
        for i in range(N):
            for j in range(i, N):
                Bk[i, j] = (ip(V[i], V[j]) - sum(pr[i][t]*pr[j][t] for t in range(len(low))))/(nrs[i]*nrs[j]); Bk[j, i] = Bk[i, j]
        Bt += Bk*QR[k]; rs += QR[k]
    Bt = Bt*rs                                      # (sum rho_k x_k)^2 <= (sum rho_k)(sum rho_k x_k^2)
    # Q-Q block: ||O q||^2 = ||m q||^2 + 2<m q, S q> + ||S q||^2 with the two leading cross terms integrated by parts:
    #   2<m q, m1 d^-1 q> = -int h1 (d^-1 q)^2 e^{eta^2/4},  h1 = (m m1)' + (eta/2) m m1
    #   2<m q, m2 phi_q'> = int h2 phi'^2 e^{eta^2/4} + 2 int m m2 phi phi' e^{eta^2/4},  h2 = -(m m2)' + (eta/2) m m2   (q = phi'' + (eta/2)phi' + phi)
    fm = mult_fun(parts, 'psi'); fmd = mult_fun(dparts(parts, 'psi'), 'psi')
    if fm is None: fm = lambda z: 0*z; fmd = lambda z: 0*z          # operator without a psi-multiplier (rho)
    sm = supR(fm)
    X = arb(0); dsm = arb(0)
    for k in COMP:
        if k == 'psi': continue
        fk = mult_fun(parts, k)
        if fk is None: continue
        dsm += supR(fk)*QR[k]
        if k == 'P1':
            fkd = mult_fun(dparts(parts, k), k)
            X += supR(lambda z: fmd(z)*fk(z) + fm(z)*fkd(z) + z/2*fm(z)*fk(z))*QR[k]**2
        elif k == 'fp':
            fkd = mult_fun(dparts(parts, k), k)
            X += supR(lambda z: -(fmd(z)*fk(z) + fm(z)*fkd(z)) + z/2*fm(z)*fk(z))*QR[k]**2 + 2*supR(lambda z: fm(z)*fk(z))*QR['f0']*QR[k]
        else:
            X += 2*sm*supR(fk)*QR[k]
    dQ2 = sm*sm + X + dsm*dsm
    best = None
    for th in [arb(2)**(arb(t)/4) for t in range(-12, 61)]:
        val = max(lmax_up(A + Bt*th), dQ2 + 1/th, key=lambda x: x.upper())
        if best is None or val.upper() < best[0].upper(): best = (arb(val.upper()), th)
    cH_ = arb((best[0].sqrt()).upper())
    Af = np.array([[float(A[i, j].mid()) for j in range(N)] for i in range(N)])
    print('  [H] %-4s Galerkin ||O P|| = %.5f (n <= %d) | Q-block: sup|m_psi| %.5f, dQ %.5f ; theta %.3f  =>  c_H <= %.5f'
          % (name, float(np.sqrt(np.linalg.eigvalsh(Af)[-1])), NP, up(sm), up(dQ2.sqrt()), float(best[1].mid()), up(cH_)), flush=True)
    return cH_
# ---------------- transfer (r8c C2 exact-core template) ----------------
def sh(x):
    z = x*x/4; zb = float(abs(z).upper()); S = 0*z; H_ = 0*z; zk = arb(1); poch = arb(1); K = 0
    while True:
        S = S + zk*z/((K+1)*poch); H_ = H_ + zk/poch
        K += 1; zk = zk*z; poch = poch*(arb(3)/2 + K)
        if K + 2.5 >= 2*zb and float(abs(zk/poch).upper()) < 1e-45: break
    eb = arb(0, arb(1e-44))
    return -arb(2)/3*(S + eb), -x/3*(H_ + eb)
pF = lambda x: M.G1(x)*sh(x)[0]
pdF = lambda x: (lambda q: M.G2(x)*q[0] + M.G1(x)*q[1])(sh(x))
AF = lambda x: 2*(1 - M.G(x) - pdF(x) - x*pF(x)/2)                    # int_0^x p
for xv in ('0.7', '2.3', '5.1'):                                        # -L p = G'  (sanity, arb finite difference)
    xx = arb(xv); hh = arb('1e-12')
    p2 = (pF(xx + hh) - 2*pF(xx) + pF(xx - hh))/hh**2
    assert abs(float((p2 + xx/2*pdF(xx) + pF(xx) + M.G1(xx)).mid())) < 1e-8
AR = AF(R); I_o = sJR*ub; c_o = sJR
erfh = lambda x: spi*(x/2).erf()
def core_types(x, cumA):   # phi_b = kap G' - beta p on the core; psi_b = beta G'; d^-1 psi_b = beta G + c_o; d^-1 phi_b = kap(G-G(R)) + beta(A(R)-A) + I_o
    GR = M.G(R)
    return {'kap': {'fp': M.G2(x), 'f0': M.G1(x), 'f1': M.G(x) - GR, 'f2': erfh(x) - x*GR},
            'beta': {'psi': M.G1(x), 'P1': M.G(x), 'P2': erfh(x), 'fp': -pdF(x), 'f0': -pF(x), 'f1': AR - AF(x), 'f2': x*AR - cumA},
            'co': {'P1': arb(1), 'P2': x}, 'Io': {'f1': arb(1), 'f2': x}}
NCELL = 1400
def tnorm(f, lin=False):    # ||f||_{w,(R,inf)} (half line), exact w; integrands are Gaussian-small beyond R+40
    h = (lambda z: f(z)*(z - R)) if lin else f
    tl = (h(ZE)**2).tailint(R + 40); TAILS['int_max'] = tl if tl.upper() > TAILS.get('int_max', arb(0)).upper() else TAILS.get('int_max', arb(0))
    return (M.integ(lambda z: h(z)**2*wex(z), R, R + 40) + tl).sqrt()   # [R+40, inf) ENCLOSED (Lemmas T2/T3; 307 asserted 1e-60)
def transfer(name, parts, cH_):
    fs = {k: mult_fun(parts, k) for k in COMP}
    hc = R/NCELL; acc = {t: arb(0) for t in ('kap', 'beta', 'co', 'Io')}; Bc = arb(0)
    for i in range(NCELL):
        x0 = hc*i; x1 = hc*(i+1); Xc = arb(((x0+x1)/2).mid(), (hc/2).mid()*1.000001)
        cumA = Bc + AF(Xc)*arb((hc/2).mid(), (hc/2).mid()*1.000001)
        E = (Xc*Xc/4).exp()
        for t, comps in core_types(Xc, cumA).items():
            Y = 0*Xc
            for k, v in comps.items():
                if fs[k] is not None: Y = Y + fs[k](Xc)*v
            acc[t] += Y**2*E*hc
        Bc = Bc + AF(Xc)*hc
    nY = {t: arb(acc[t].upper()).sqrt() for t in acc}
    core = kst*nY['kap'] + beta*nY['beta'] + c_o*nY['co'] + I_o*nY['Io']
    P2R = beta*spi + c_o*R
    f2R = kst*(spi + R*M.G(R)) + beta*abs(R*AR - Bc) + R*I_o
    tail = arb(0)
    for k, f in fs.items():
        if f is None: continue
        if k == 'psi': tail += supR(f, R, 60, 2000)*psib
        elif k == 'f0': tail += supR(f, R, 60, 2000)*ub
        elif k == 'fp': tail += supR(f, R, 60, 2000)*ubd
        elif k == 'P1': tail += tnorm(f)*sJR*psib
        elif k == 'f1': tail += tnorm(f)*sJR*ub
        elif k == 'P2': tail += tnorm(f)*K2*psib
        elif k == 'f2': tail += tnorm(f)*K2*ub
    D = cH_*beta*nG1H + core + tail
    cw_ = arb(((cH_**2 + D**2).sqrt()).upper())
    print('  [w] %-4s core |Y| kap %.4f beta %.4f co %.4f Io %.4f -> core %.5f ; tail %.2e ; D %.5f  =>  c^w <= %.5f'
          % (name, up(nY['kap']), up(nY['beta']), up(nY['co']), up(nY['Io']), up(core), up(tail), up(D), up(cw_)), flush=True)
    return cw_
print('307 ag: R0 %s D %s | eps0 %.6f g %.6f | beta %.5f kap* %.5f ub %.5f JR %.3e J2R %.3e | NP %d'
      % (os.environ.get('R0V'), os.environ.get('PPL_D'), up(e0), float(g.mid()), up(beta), up(kst), up(ub), up(JR), up(J2R), NP), flush=True)
# ---------------- 314 (1): the H -> w transfer RE-DERIVED (independent constants; 314 doc sec 1) ----------------
# psi in L^2_w (half line), odd, psi = L phi, phi odd flux-free (int_0^inf eta phi = 0); psi is then automatically flux-free
# (int eta L phi = 0).  a = ||psi 1_[0,R]||_w, b = ||psi 1_(R,inf)||_w, a^2 + b^2 = 1.
#  (i)   beta := -(int_R^inf eta psi)/(int_0^inf eta G') kills the flux of psi_in := psi 1_[0,R]: psi_H := psi_in + beta G' is odd, in H and
#        H-orthogonal to G' (<., G'>_H = -(1/2) flux), i.e. in the range of L on the H flux-free class (span phi_n, n >= 3 odd).
#        int_0^inf eta G' = -sqrt(pi)  =>  |beta| <= bh b, bh := J2R^{1/2}/sqrt(pi)  (Cauchy-Schwarz, J2R = int_R^inf eta^2/w).
#  (ii)  phi_H := flux-free L^{-1} psi_H;  psi_b := psi - psi_H, phi_b := phi - phi_H (flux-free, L phi_b = psi_b).
#        ||psi_b||_w <= b + |beta| ||G'||_H <= b(1 + bh nG1) =: b psih ;  ||phi_b||_w <= ||psi_b||_w/g =: b ubh   (Q >= g||.||^2, Q <= <-L.,.>).
#  (iii) on [0,R]: psi_b = -beta G'.  d^{-1} := -int_eta^inf: d^{-1}psi_b = -beta G - c, c := int_R^inf psi, |c| <= b JR^{1/2};
#        int_0 d^{-1}psi_b = -beta int_0^eta G - c eta.  L p = -G' (p = G' s, p'(0) = 0) and L G' = 0, odd  =>  phi_b = kappa G' + beta p;
#        flux(phi_b) = 0  =>  |kappa| <= b (bh |int_0^R eta p| + J2R^{1/2} ubh)/|int_0^R eta G'| =: b kh.
#        d^{-1}phi_b = kappa (G - G(R)) - beta int_eta^R p - I, I := int_R^inf phi_b, |I| <= b JR^{1/2} ubh;  int_0 d^{-1}phi_b likewise.
#  (iv)  core:  ||O psi||_{w,[0,R]} = ||O psi||_{H,[0,R]} <= c_H ||psi_H||_H + ||O psi_b||_{H,[0,R]} <= c_H a + b D1,
#        D1 := c_H bh ||G'||_H + kh|Y_kap| + bh|Y_beta| + JR^{1/2}|Y_co| + JR^{1/2} ubh |Y_Io|   (Y_t = O applied to the type-t core comps).
#  (v)   tail (eta > R), FULL psi: psi -> psi_out (<= b);  d^{-1}psi(eta) = -int_eta^inf psi_out, |.| <= b J(eta)^{1/2} <= b JR^{1/2};
#        int_0 d^{-1}psi(eta) = -int_eta^inf d^{-1}psi (flux-free: int_0^inf d^{-1}psi = -int eta psi = 0), |.| <= b K2;  phi, phi', d^{-1}phi,
#        int_0 d^{-1}phi: ||phi|| <= 1/g, ||phi'|| <= s1g, and the same J/K2 bounds with ||phi||_w (phi flux-free).  =>  ||O psi||_{w,tail} <= b T_b + T_1.
#  (vi)  ||O psi||_w^2 <= (c_H a + D1 b)^2 + (T_b b + T_1)^2, maximised over a^2 + b^2 = 1 by an interval scan in theta (rigorous);
#        307's template form sqrt(c_H^2 + (D1 + T_b + T_1)^2) is an upper bound of the same (Cauchy-Schwarz) and is printed for comparison.
def _rint_cells(f, a, b, n):
    a, b = arb(a), arb(b); S = arb(0)
    for i in range(n):
        x0 = a + (b-a)*i/n; x1 = a + (b-a)*(i+1)/n
        S += f(arb(((x0+x1)/2).mid(), ((x1-x0)/2).mid()*1.000001 + 1e-30))*(x1 - x0)
    return S
_LT = 60
_wlow_tail = lambda k: (R*R/4).exp()**-1*R**(4*c_)*(R + _LT)**(k + 1 - 4*c_)/(4*c_ - k - 1)   # m(eta) - m(R) >= 2c log(eta/R) (r >= 2c/eta)
JR4 = M.integ(lambda z: 1/wex(z), R, R + _LT) + _wlow_tail(0)
J2R4 = M.integ(lambda z: z*z/wex(z), R, R + _LT) + _wlow_tail(2)
bh = J2R4.sqrt()/spi
assert abs(float((M.integ(lambda z: z*M.G1(z), 0, 40) + spi).mid())) < 1e-30          # int_0^inf eta G' = -sqrt(pi) (to 40; tail e^{-400})
nG1h = (M.integ(lambda z: M.G1(z)**2*M.E4(z), 0, 40) + (ZE*ZE/4*(-(ZE*ZE)/2).exp()).tailint(40)).sqrt()   # ||G'||_H, tail ENCLOSED
psih = 1 + bh*nG1h; ubh = psih/g; sJ4 = JR4.sqrt()
Ip = _rint_cells(lambda z: z*pF(z), 0, R, 1400)                                           # int_0^R eta p
IG = R*M.G(R) - M.Gm(R)                                                                     # int_0^R eta G' (exact)
kh = (bh*abs(Ip) + J2R4.sqrt()*ubh)/abs(IG)
print('314 transfer constants (independent): JR %.6e (r8c %.6e) J2R %.6e (r8c %.6e) | bh %.6f (r8c beta %.6f) kh %.6f (r8c kap %.6f) ubh %.6f (r8c ub %.6f) |G\'|_H %.6f'
      % (up(JR4), up(JR), up(J2R4), up(J2R), up(bh), up(beta), up(kh), up(kst), up(ubh), up(ub), up(nG1h)), flush=True)
def transfer314(name, parts, cH_):
    fs = {k: mult_fun(parts, k) for k in COMP}
    hc = R/NCELL; acc = {t: arb(0) for t in ('kap', 'beta', 'co', 'Io')}
    Ap = arb(0); cumA = arb(0)                                    # A(eta) = int_0^eta p, cumA = int_0^eta A (cell enclosures, NOT the closed form)
    ApR = _rint_cells(pF, 0, R, NCELL)
    GR = M.G(R)
    for i in range(NCELL):
        Xc = arb(((hc*i + hc*(i+1))/2).mid(), (hc/2).mid()*1.000001)
        hb = arb((hc/2).mid(), (hc/2).mid()*1.000001)             # [0, h] ball for partial-cell offsets
        Pc = pF(Xc); Aball = Ap + Pc*hb; Cball = cumA + Aball*hb
        comps = {'kap': {'fp': M.G2(Xc), 'f0': M.G1(Xc), 'f1': M.G(Xc) - GR, 'f2': erfh(Xc) - Xc*GR},
                 'beta': {'psi': M.G1(Xc), 'P1': M.G(Xc), 'P2': erfh(Xc), 'fp': -pdF(Xc), 'f0': -pF(Xc), 'f1': ApR - Aball, 'f2': Xc*ApR - Cball},
                 'co': {'P1': arb(1), 'P2': Xc}, 'Io': {'f1': arb(1), 'f2': Xc}}
        E = (Xc*Xc/4).exp()
        for t, cm in comps.items():
            Y = 0*Xc
            for k, v in cm.items():
                if fs[k] is not None: Y = Y + fs[k](Xc)*v
            acc[t] += Y**2*E*hc
        Ap = Ap + Pc*hc; cumA = cumA + Aball*hc
    nY = {t: arb(acc[t].upper()).sqrt() for t in acc}
    D1 = cH_*bh*nG1h + kh*nY['kap'] + bh*nY['beta'] + sJ4*nY['co'] + sJ4*ubh*nY['Io']
    Tb = arb(0); T1 = arb(0)
    for k, f in fs.items():
        if f is None: continue
        if k == 'psi': Tb += supR(f, R, 60, 2000)
        elif k == 'P1': Tb += tnorm(f)*sJ4
        elif k == 'P2': Tb += tnorm(f)*K2
        elif k == 'f0': T1 += supR(f, R, 60, 2000)/g
        elif k == 'fp': T1 += supR(f, R, 60, 2000)*s1g
        elif k == 'f1': T1 += tnorm(f)*sJ4/g
        elif k == 'f2': T1 += tnorm(f)*K2/g
    best = arb(0); NT = 20000; hp = pi/2
    for j in range(NT):
        th = arb(((hp*j + hp*(j+1))/NT/2).mid(), (hp/NT/2).mid()*1.000001)
        a_, b_ = th.cos(), th.sin()
        v = (cH_*a_ + D1*b_)**2 + (Tb*b_ + T1)**2
        if v.upper() > best.upper(): best = arb(v.upper())
    cw_ = arb(best.sqrt().upper())
    tmpl = arb(((cH_**2 + (D1 + Tb + T1)**2).sqrt()).upper())
    print('  [w314] %-4s core |Y| kap %.4f beta %.4f co %.4f Io %.4f -> D1 %.5f ; tail T_b %.2e T_1 %.2e  =>  c^w <= %.5f (theta-scan) | template form %.5f'
          % (name, up(nY['kap']), up(nY['beta']), up(nY['co']), up(nY['Io']), up(D1), up(Tb), up(T1), up(cw_), up(tmpl)), flush=True)
    return cw_, tmpl
C = {}; C307 = {}; CT = {}
for nm, parts in OPS.items():
    cHv = certH(nm, parts)
    C[nm], CT[nm] = transfer314(nm, parts, cHv)
    if os.environ.get('CMP307', '1') == '1': C307[nm] = transfer(nm, parts, cHv)
    if CT[nm].upper() < C[nm].upper(): C[nm] = CT[nm]
print('TAILS (enclosed, Lemmas T1-T3): max sup over [60,inf) of any multiplier <= %s ; max int_{R+40}^inf h^2 w <= %s' % (arb(TAILS.get('sup_max', arb(0)).upper()).str(3), arb(TAILS.get('int_max', arb(0)).upper()).str(3)))
# ---------------- assembly ----------------
kapL = 1 + e0*(o['CLW'] + e0*M.leakc*M.lT1*o['lfac']/(1 - e0*o['TbW']))/(1 - e0*o['CLW'])   # 282 Lemma K
kapK = 1/(1 - e0*C['K'])                                                                     # psi = w + eps K psi, Neumann
kap = kapK if kapK.upper() < kapL.upper() else kapL
Gt = lambda z, ee=e0: M.G(z)/(1 - ee*M.G(z))
sigS = supR(lambda z: (3*M.G1(z)*(1 + e0*Gt(z)))**2/Gt(z), 0, 60, 6000,
            tail_f=lambda z: 9*(z*z/4)*M.G(z)*(1 + e0/(1 - e0))**2)   # tail majorant: mS^2/Gt = 9 G1^2 (1+eps Gt)^2 (1-eps G)/G, Gt <= G/(1-eps)                    # sup mS^2/Gt (eps0; increasing in eps)
cFV = C['FV0'] if C['FV0'].upper() > C['FVe'].upper() else C['FVe']                         # affine in eps: max of the ends
sq = e0/4*sigS*kap**2/g; lin = e0*cFV*kap/g; rem = e0**3/(1 - e0)*C['rho']*kap*iw*cw
# tails:  <2s f',w>_tail and <2s A_R psi,w>_tail.  f' = eps Gt w' + eps Fh psi, Fh = F1 + eps Gt K1; |Gt| <= G/(1-eps); 2s <= eta/2
t1 = e0*supR(lambda z: 2*s_(z)*M.G(z), R, 60, 2000)/(1 - e0)*cw*iw
rd = {'psi': kap*iw, 'f0': kap*iw/g, 'fp': s1g*kap*iw}
dJ = J0.sqrt()
t2 = arb(0)
for k in COMP:
    parts = op(F1t, '1/4') + op(K1t, '1/2', e0/(1 - e0))
    if not any(kk == k for (_, kk, _, _) in parts): continue
    fa = mult_fun(parts, k, absval=True)
    if k in rd: t2 += supR(lambda z: 2*s_(z)*fa(z), R, 60, 2000)*rd[k]
    elif k in ('P1', 'f1'): t2 += tnorm(lambda z: z/2*fa(z))*sJR*(rd['psi'] if k == 'P1' else rd['f0'])
    else: t2 += tnorm(lambda z: z/2*fa(z))*K2*(rd['psi'] if k == 'P2' else rd['f0'])
tails = t1 + 2*e0*t2*iw          # x2: the A_R tail term is dominated by the same multipliers
a3 = sq + lin + rem + tails
print('kappa: Lemma K %.5f | Neumann 1/(1 - eps0 cK^w) %.5f -> used %.5f' % (up(kapL), up(kapK), up(kap)))
print('sigma_S = sup mS^2/Gt = %.5f ; c_FV^w = %.5f ; c_rho^w = %.5f' % (up(sigS), up(cFV), up(C['rho'])))
print('a3_AG(eps0) <= (eps/4) sigS kap^2/g %.5f + eps cFV kap/g %.5f + rho %.2e + tails %.2e = %.5f'
      % (up(sq), up(lin), up(rem), up(tails), up(a3)))
print('A3K = a3_AG(eps0)/eps0 = %.5f  (a3_AG(eps)/eps is nondecreasing on (0, eps0]: every factor is, cFV by convexity)' % up(a3/e0))
print('total %.1fs' % (time.time() - t0))
