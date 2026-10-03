# 307 route (a): rigorous (python-flint arb) level-3 AG row in the r8c weight.
# Run: OMP_NUM_THREADS=1 PPL_NU=0.03076923076923077 PPL_D=1.47 R0V=300 python3 ag307.py [NP]      (NP = top Galerkin mode)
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
TINY = arb(0, arb(10)**-30)     # all multipliers are poly (deg <= 7, |coef| <= 8) x e^{-eta^2/8} or faster: < 1e-80 beyond 60
def supR(f, a=0, b=60, n=6000): return supabs(f, a, b, n) + TINY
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
    return (M.integ(lambda z: h(z)**2*wex(z), R, R + 40) + arb(0, arb(10)**-60)).sqrt()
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
C = {}
for nm, parts in OPS.items():
    C[nm] = transfer(nm, parts, certH(nm, parts))
# ---------------- assembly ----------------
kapL = 1 + e0*(o['CLW'] + e0*M.leakc*M.lT1*o['lfac']/(1 - e0*o['TbW']))/(1 - e0*o['CLW'])   # 282 Lemma K
kapK = 1/(1 - e0*C['K'])                                                                     # psi = w + eps K psi, Neumann
kap = kapK if kapK.upper() < kapL.upper() else kapL
Gt = lambda z, ee=e0: M.G(z)/(1 - ee*M.G(z))
sigS = supR(lambda z: (3*M.G1(z)*(1 + e0*Gt(z)))**2/Gt(z), 0, 60, 6000)                    # sup mS^2/Gt (eps0; increasing in eps)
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
