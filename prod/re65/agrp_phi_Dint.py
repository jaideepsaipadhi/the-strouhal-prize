# agrp_phi.py -- rigorous (python-flint/arb) constants for the VORTICITY-variable far-wake operators (phi = d_eta f),
# S-symmetric class (phi ODD), H = L^2(e^{eta^2/4}).  Round 6, PPL 010 group A.
#
# Operators (x = eta/sqrt2, G = e^{-eta^2/4} = e^{-x^2/2}, phi_n = d^n G = c_n He_n(x) e^{-x^2/2}, c_n = (-1/sqrt2)^n):
#   T~ phi = G phi - V phi,  V phi = G'' int_0^eta d^{-1}phi,  d^{-1}phi = -int_eta^inf phi
#       T~ phi_n = G phi_n - G'' phi_{n-2} (n>=3),   T~ phi_1 = G G' - sqrt(pi) G'' erf(eta/2)
#   G~ = G + G' d^{-1}:  G~ phi_n = G phi_n + G' phi_{n-1},  (phi_0 = G)
#   L_phi = L + 1/2 (u'' + (eta/2)u' + u);  -L_phi phi_n = ((n-1)/2) phi_n;  flux mode phi_1;  Lam' = -L_phi + (1/2)Pi_1.
# Adjoints on the odd class (half-line kernels, checked numerically below):
#   T~* phi_m = -m G phi_{m-2} - m(m-1)/4 G phi_{m-4}  (m>=5);  T~* phi_3 = -3 G phi_1 - (3/2)sqrt(pi) G erf(eta/2);
#   T~* phi_1 = -sqrt(pi) G erf(eta/2);   G~* phi_m = -(m/2) G phi_{m-2} (m>=3),  G~* phi_1 = -(sqrt(pi)/2) G erf(eta/2).
# Commutator identity (sympy-verified at start, exact rationals):
#   L_phi T~ = T~ L_phi - T~/2 + 2 B~,  B~ phi = G' phi' - G''' d^{-1}phi   (= d B d^{-1}, B from round 4c)
#   => K~ := Lam' T~ Lam'^{-1} = T~ + (1/2) T~ Lam'^{-1} - 2 B~ Lam'^{-1}  on the flux-free odd class (n >= 3).
# Tails (Q = odd modes n >= nQ = NN+1, lamN = NN/2 = min eigenvalue of Lam' on Q):
#   ||QT~Q|| <= 1 + ||V Q||_HS;  ||QG~Q|| <= 1 + ||G'd^{-1} Q||_HS;
#   ||Q Lam'^{1/2} T~ Lam'^{-1/2} Q|| <= sqrt(1+1/lamN) + (2e)^{-1/2}/sqrt(lamN) + ||dVQ||_HS/sqrt(lamN)
#       (uses ||Lam'^{1/2}y||^2 <= ||y'||^2 - ||y||^2/2 and ||v'||^2 = <Lam'v,v> + ||v||^2 for v in Q);
#   ||E Q|| (C_L) <= Tbar/(2lamN) + 2[(2e)^{-1/2} sqrt(1/lamN + 1/lamN^2) + sup|G'''| sqrt(2/nQ)/lamN].
# HS norms on the odd class: ||K||_HS^2 = int_0^inf int_0^inf k(x,t)^2 w(x)/w(t) dt dx, minus exact P-part.
import os as _os
_NU=_os.environ.get('PPL_NU','0.04'); _D=_os.environ.get('PPL_D','1.52')
# [253] D may be a point 'x', an arb ball '[m +/- r]', or an interval 'lo,hi' (arb union).
def _Dparse(s):
    from flint import arb as _a
    if ',' in s:
        lo, hi = s.split(','); return _a(lo).union(_a(hi))
    return _a(s)
_DHI = _D.split(',')[-1]   # mpmath paths: upper endpoint (worst case; monotone increasing in D, see doc 253 §2)

import sys, time
import numpy as np
from flint import arb, acb, arb_poly, arb_mat, ctx
t0 = time.time()
# ---------- symbolic check of the commutator identity ----------
if '--nosym' not in sys.argv:
    import sympy as sp
    e = sp.symbols('eta', real=True); Gs = sp.exp(-e**2 / 4)
    Lf = lambda u: sp.diff(u, e, 2) + e / 2 * sp.diff(u, e) + u / 2
    Lp = lambda u: Lf(u) + u / 2
    def I0(u): F = sp.integrate(u, e); return F - F.subs(e, 0)
    Tt = lambda ph, fi: Gs * ph - sp.diff(Gs, e, 2) * I0(fi)
    for f in [sp.exp(-e**2 / 3) * (1 + e**2), e**2 * sp.exp(-e**2 / 5)]:
        ph = sp.diff(f, e)
        assert sp.simplify(sp.diff(Lf(f), e) - Lp(ph)) == 0          # d L = L_phi d, so d^{-1} L_phi phi = L f
        r = Lp(Tt(ph, f)) - (Tt(Lp(ph), Lf(f)) - Tt(ph, f) / 2 + 2 * (sp.diff(Gs, e) * sp.diff(ph, e) - sp.diff(Gs, e, 3) * f))
        vals = [abs(sp.N(r.subs(e, sp.Rational(v, 10)), 40)) for v in (3, 11, 27, -19)]
        assert max(vals) < 1e-100, vals
    print('sympy: L_phi T~ = T~ L_phi - T~/2 + 2(G\'d - G\'\'\'d^{-1}) verified (exact rationals, 2 test fns x 4 pts)')
args = [a for a in sys.argv[1:] if not a.startswith('--')]
ctx.prec = 300
NN = int(args[0]) if args else 60
NN += NN % 2
IDX = list(range(1, NN, 2)); N = len(IDX); nQ = NN + 1; lamN = arb(NN) / 2
pi = arb.pi(); s2 = arb(2).sqrt(); spi = pi.sqrt(); half = arb(1) / 2; is2 = 1 / s2; one = arb(1)
X = arb_poly([0, 1])
He = [arb_poly([1]), X]
for n in range(1, NN + 4): He.append(X * He[n] - n * He[n - 1])
c = [(-is2) ** n for n in range(NN + 5)]
GH = [(k + half).gamma() for k in range(2 * NN + 20)]
def gint(p, a):
    co = p.coeffs(); s = arb(0)
    for k in range(0, len(co), 2): s += co[k] * GH[k // 2] / a ** (k // 2 + half)
    return s
nrm2 = [s2 * arb(2) ** (-n) * arb(n).fac() * (2 * pi).sqrt() for n in range(NN + 4)]
# function = list of terms (poly in x, a, erf?) : p(x) e^{-a x^2} [erf(x/sqrt2)]
def P(n): return c[n] * He[n]
def ph(n): return [(P(n), half, False)]
Gp = -X * is2                      # G'/G
Gpp = (X * X - 1) * half           # G''/G
Gppp = s2 / 4 * (3 * X - X * X * X)  # G'''/G
def scal(s, F): return [(s * p, a, e) for (p, a, e) in F]
def add(*Fs): return [t for F in Fs for t in F]
def deriv(F):
    out = []
    for (p, a, e) in F:
        out.append(((p.derivative() - 2 * a * X * p) * is2, a, e))
        if e: out.append((p * (1 / spi), a + half, False))
    return out
Lc = 40
def quad(f, g):
    # int f g e^{x^2/2} sqrt2 dx on [-Lc,Lc]; integrands <= poly(x) e^{-x^2/2} with poly degree <= 2NN+10: tail < 1e-250
    def fn(F):
        def ev(z):
            s = acb(0)
            for (p, a, e) in F:
                v = p(z) * (-(z * z) * a).exp()
                if e: v = v * (z * is2).erf()
                s += v
            return s
        return ev
    fa, fb = fn(f), fn(g)
    v = acb.integral(lambda z, _: fa(z) * fb(z) * (z * z / 2).exp(), -Lc, Lc, rel_tol=arb(2) ** -100).real
    return s2 * v + arb(0, arb(10) ** -250)
def ip(F, H):
    s = arb(0); qf = [t for t in F if t[2]]; qh = [t for t in H if t[2]]
    for (p, a, e) in F:
        if e: continue
        for (q, b, e2) in H:
            if e2: continue
            s += s2 * gint(p * q, a + b - half)
    if qf or qh:
        s += quad(qf, H) + quad([t for t in F if not t[2]], qh)
    return s
def nr(n): return nrm2[n].sqrt()
erfG = [(arb_poly([1]), half, True)]      # G erf(eta/2)
def Tt(n):
    if n == 1: return [(c[1] * He[1], one, False), (-spi * Gpp, half, True)]
    return [(P(n), one, False), (-Gpp * P(n - 2), one, False)]
def Tts(m):
    if m == 1: return scal(-spi, erfG)
    if m == 3: return [(-3 * P(1), one, False)] + scal(-3 * spi / 2, erfG)
    return [(-m * P(m - 2) - arb(m * (m - 1)) / 4 * P(m - 4), one, False)]
def Gt(n): return [(P(n), one, False), (Gp * (P(n - 1) if n >= 1 else arb_poly([1])), one, False)]
def Gts(m):
    if m == 1: return scal(-spi / 2, erfG)
    return [(-arb(m) / 2 * P(m - 2), one, False)]
def Vf(n):   # V phi_n
    if n == 1: return [(spi * Gpp, half, True)]
    return [(Gpp * P(n - 2), one, False)]
# ---------- adjoint sanity checks (numerical, would catch sign/formula errors) ----------
for (Fop, Fad) in ((Tt, Tts), (Gt, Gts)):
    for m in (1, 3, 5, 7):
        for n in (1, 3, 5, 9):
            l, r = ip(ph(m), Fop(n)), ip(Fad(m), ph(n))
            assert abs(float((l - r).mid())) < 1e-20 * max(1, abs(float(l.mid()))), (m, n, l, r)
print('adjoint formulas T~*, G~* verified on 16 pairs each')
def gram(cols):
    M = arb_mat(N, N)
    for i in range(N):
        for j in range(i, N):
            M[i, j] = ip(cols[i], cols[j]) / (nr(IDX[i]) * nr(IDX[j])); M[j, i] = M[i, j]
    return M
def matA(op):
    M = arb_mat(N, N)
    for i, m in enumerate(IDX):
        for j, n in enumerate(IDX): M[i, j] = ip(ph(m), op(n)) / (nr(m) * nr(n))
    return M
def lmax_up(M):
    n_ = M.nrows()
    Mf = np.array([[float(M[i, j].mid()) for j in range(n_)] for i in range(n_)])
    e = float(np.linalg.eigvalsh((Mf + Mf.T) / 2)[-1])
    for fac in (1e-12, 1e-9, 1e-6, 1e-3):
        mu = arb(e + fac * max(1.0, abs(e)))
        R = [[(mu if i == j else 0) - M[i, j] for j in range(n_)] for i in range(n_)]
        ok = True
        for k in range(n_):
            if not R[k][k] > 0: ok = False; break
            for i in range(k + 1, n_):
                f = R[i][k] / R[k][k]
                for j in range(k + 1, n_): R[i][j] -= f * R[k][j]
        if ok: return mu
    raise RuntimeError('lambda_max certificate failed')
def sq_up(x): x = arb(x.upper()); return (x if x > 0 else arb(0)).sqrt()
def refined(A_, CG, BG, d, tag):
    beta2 = lmax_up(BG); best = None
    for th in [arb(2) ** (arb(k) / 4) for k in range(-10, 27)]:
        for rho in [arb(k) / 40 for k in range(1, 41, 2)]:
            second = beta2 + rho + (1 + 1 / th) * d * d
            if best is not None and second.upper() > best: continue
            M = A_.transpose() * A_ + CG * (1 + th) + A_.transpose() * BG * A_ * (1 / rho)
            first = lmax_up(M)
            val = max(float(arb(first.upper()).mid()), float(arb(second.upper()).mid()))
            if best is None or val < best: best = val; arg = (th, rho, first, second)
    th, rho, first, second = arg
    bound = sq_up(arb(max(first.upper(), second.upper())))
    print('  %-7s NN %d theta %.2f rho %.3f  => <= %s' % (tag, NN, float(th.mid()), float(rho.mid()), bound.str(12, radius=False)), flush=True)
    return bound
def lower(A_):
    Af = np.array([[float(A_[i, j].mid()) for j in range(A_.ncols())] for i in range(A_.nrows())])
    v = np.linalg.svd(Af)[2][0]; va = arb_mat([[arb(float(x))] for x in v])
    Av = A_ * va; num = sum([Av[i, 0] ** 2 for i in range(A_.nrows())]); den = sum([va[i, 0] ** 2 for i in range(len(v))])
    return float((num / den).sqrt().lower())
def hs_int(fun):  # int_0^Lc(eta) fun(eta) d eta, integrand entire, Gaussian tail < 1e-250 beyond eta=60
    return acb.integral(lambda z, _: fun(z), 0, 60, rel_tol=arb(2) ** -100).real + arb(0, arb(10) ** -250)
E_ = lambda z: spi * (1 - (z / 2).erf())                              # int_x^inf e^{-t^2/4}
I2 = lambda z: -2 * z * (-(z * z) / 4).exp() + 2 * spi * (z / 2).erf()  # int_0^x t^2 e^{-t^2/4}
g1 = lambda z: -z / 2                                                   # G'/G   (eta variable)
g2 = lambda z: z * z / 4 - half                                         # G''/G
g3 = lambda z: 3 * z / 4 - z * z * z / 8                                # G'''/G
W = lambda z: (-(z * z) / 4).exp()                                      # G^2 e^{eta^2/4}
HS_V = hs_int(lambda z: g2(z) ** 2 * W(z) * (I2(z) + z * z * E_(z)))
HS_dV = hs_int(lambda z: W(z) * (g3(z) ** 2 * (I2(z) + z * z * E_(z)) + 2 * g3(z) * g2(z) * z * E_(z) + g2(z) ** 2 * E_(z)))
HS_Gd = hs_int(lambda z: g1(z) ** 2 * W(z) * E_(z))
hsV = HS_V - sum([ip(Vf(n), Vf(n)) / nrm2[n] for n in IDX])
hsdV = HS_dV - sum([ip(deriv(Vf(n)), deriv(Vf(n))) / nrm2[n] for n in IDX])
Gd1 = lambda n: [(Gp * (P(n - 1) if n > 1 else arb_poly([1])), one, False)]
hsGd = HS_Gd - sum([ip(Gd1(n), Gd1(n)) / nrm2[n] for n in IDX])
print('HS^2 (odd class): V %s  dV %s  G\'d^-1 %s ; Q-tails %s %s %s' % tuple(x.str(8, radius=False) for x in (HS_V, HS_dV, HS_Gd, arb(hsV.upper()), arb(hsdV.upper()), arb(hsGd.upper()))))
print('setup %.1fs' % (time.time() - t0), flush=True)
# ---------- ||T~|| ----------
TC = [Tt(n) for n in IDX]; TS = [Tts(m) for m in IDX]
A = matA(Tt); At = A.transpose()
GT = gram(TC); GS = gram(TS)
dT = 1 + sq_up(hsV)
Tbar = refined(A, GT - At * A, GS - A * At, dT, '||T~||')
# ---------- C_T~ = ||Lam'^{1/2} T~ Lam'^{-1/2}|| ----------
lam = [arb(max(n - 1, 1)) / 2 for n in IDX]
Lh = arb_mat(N, N); Lhi = arb_mat(N, N)
for i in range(N): Lh[i, i] = lam[i].sqrt(); Lhi[i, i] = 1 / lam[i].sqrt()
dTC = [deriv(F) for F in TC]
fl = [ip(F, ph(1)) for F in TC]
GD = arb_mat(N, N)
for i in range(N):
    for j in range(i, N):
        v = ip(dTC[i], dTC[j]) - GT[i, j] * nr(IDX[i]) * nr(IDX[j]) + half * fl[i] * fl[j] / nrm2[1]
        GD[i, j] = v / (nr(IDX[i]) * nr(IDX[j])); GD[j, i] = GD[i, j]
AS = Lh * A * Lhi
dS = (1 + 1 / lamN).sqrt() + (1 / (2 * arb(1).exp())).sqrt() / lamN.sqrt() + sq_up(hsdV) / lamN.sqrt()
CT = refined(AS, Lhi * (GD - At * Lh * Lh * A) * Lhi, Lh * (GS - A * At) * Lh * (1 / lamN), dS, 'C_T~')
# ---------- ||G~|| ----------
AG = matA(Gt)
dG = 1 + min(sq_up(hsGd), (1 / (2 * arb(1).exp()) * 2 / arb(nQ)).sqrt(), key=lambda x: x.upper())   # ||G'd^{-1}Q|| <= sup|G'| ||d^{-1}Q|| <= (2e)^{-1/2} sqrt(2/nQ)
Gbar = refined(AG, gram([Gt(n) for n in IDX]) - AG.transpose() * AG, gram([Gts(m) for m in IDX]) - AG * AG.transpose(), dG, '||G~||')
# ---------- ||Z||, Z = T~/2 - G~ (the exact zero-order operator in h_tau = L_phi phi + eps Z phi) ----------
Zc = lambda n: add(scal(half, Tt(n)), scal(-1, Gt(n)))
Zs = lambda m: add(scal(half, Tts(m)), scal(-1, Gts(m)))
AZ = matA(Zc)
dZ = half + sq_up(hsV) / 2 + (1 / (2 * arb(1).exp()) * 2 / arb(nQ)).sqrt()   # Z = -G/2 - V/2 - G'd^{-1}
Zbar = refined(AZ, gram([Zc(n) for n in IDX]) - AZ.transpose() * AZ, gram([Zs(m) for m in IDX]) - AZ * AZ.transpose(), dZ, '||Z||')
# ---------- C_L~ = ||Lam' T~ Lam'^{-1}|| on the flux-free odd class (n>=3) ----------
def Kt(n):
    l = arb(n - 1) / 2
    return add(scal(1 + 1 / (2 * l), Tt(n)), [(-(2 / l) * Gp * P(n + 1), one, False), ((2 / l) * Gppp * P(n - 1), one, False)])
KC = [None if n == 1 else Kt(n) for n in IDX]
AK = arb_mat(N, N); GK = arb_mat(N, N)
for j, n in enumerate(IDX):
    if n == 1: continue
    for i, m in enumerate(IDX): AK[i, j] = ip(ph(m), KC[j]) / (nr(m) * nr(n))
    for jj in range(j, N):
        if IDX[jj] == 1: continue
        GK[j, jj] = ip(KC[j], KC[jj]) / (nr(n) * nr(IDX[jj])); GK[jj, j] = GK[j, jj]
Mn = refined(AK, GK - AK.transpose() * AK, GS - A * At, dT, '||M||')
r1, r2 = 6 - 2 * arb(6).sqrt(), 6 + 2 * arb(6).sqrt()   # critical points of G''' (roots of G'''')
supG3 = max([abs(g3(r.sqrt()) * (-r / 4).exp()) for r in (r1, r2)], key=lambda x: x.upper())
supG3 = arb(supG3.upper())
EQ = Tbar / (2 * lamN) + 2 * ((1 / (2 * arb(1).exp())).sqrt() * (1 / lamN + 1 / (lamN * lamN)).sqrt() + supG3 * (arb(2) / nQ).sqrt() / lamN)
CL = arb((Mn + EQ).upper())
print('  C_L~  <= ||M|| + ||EQ|| = %s + %s = %s   (sup|G\'\'\'| = %s)' % (Mn.str(8, radius=False), arb(EQ.upper()).str(6, radius=False), CL.str(8, radius=False), supG3.str(8, radius=False)))
# ---------- flux-mode (phi_1) leak ----------
nerf = ip(erfG, erfG).sqrt()                               # ||G erf(eta/2)||_H
leakc = spi * nerf / pi.root(4)                            # |<phi,phi1^>| <= eps * leakc * ||phi||
u1 = Tt(1)
LpTphi1 = add(scal(-half, u1), scal(2, [(Gp * P(2), one, False)]), scal(-2, [(Gppp, one, False)]))  # L_phi T~ phi_1 via identity
# direct check: L_phi u = u'' + (eta/2)u' + u   (eta/2 u' = (x/sqrt2) u' in x-poly form)
du = deriv(u1); direct = add(deriv(du), [(p * X * is2, a, e) for (p, a, e) in du], u1)
diff = add(LpTphi1, scal(-1, direct))
assert float(ip(diff, diff).upper()) < 1e-40
lT1 = ip(LpTphi1, LpTphi1).sqrt() / nr(1)
print('  leak: ||G erf||_H = %s, leakc = %s ; ||L_phi T~ phi1^|| = %s (identity == direct)' % (nerf.str(10, radius=False), leakc.str(10, radius=False), lT1.str(10, radius=False)))
print('lower bounds (Rayleigh): ||T~|| >= %.6f  C_T~ >= %.6f  ||G~|| >= %.6f  ||Z|| >= %.6f  ||K~P|| >= %.6f' % (lower(A), lower(AS), lower(AG), lower(AZ), lower(AK)))
print('compute %.1fs' % (time.time() - t0), flush=True)
# ---------- Gamma, Gamma_g, Gamma_1 ----------
D = _Dparse(_D); nu = arb(_NU); Acoef = D / (4 * pi * nu).sqrt()
Tb, Cb, Gb, Zb = arb(Tbar.upper()), arb(CT.upper()), arb(Gbar.upper()), arb(Zbar.upper())
print('\nA = %s ; threshold R0 > (2 A C_T~)^2 = %.3f' % (Acoef.str(8, radius=False), float(((2 * Acoef * Cb) ** 2).upper())))
def up(x): return '%.4f' % float(arb(x.upper()).mid())
for (zlab, Z0, Za) in (('round-3 formulas: c2 = (T~/2+G~)/(1-eT), a zero-order (G~+T~)', Tb / 2 + Gb, Gb + Tb), ('sharp: zero-order operator Z = T~/2-G~ in c2 and a', Zb, Zb)):
  print('==', zlab)
  for Ri in (100, 200, 300, 400):
    R0 = arb(Ri); e0 = Acoef / R0.sqrt()
    if not e0 * Cb < half: print(Ri, 'below threshold'); continue
    c2 = Z0 / (1 - e0 * Tb)
    Gref = (1 + e0 * Tb) * (2 * Acoef * c2 / R0.sqrt()).exp() / (1 - e0 * Tb)
    out = ['R0 %d eps0 %s eps0*C_T~ %s c2 %s Gamma_ref2 %s' % (Ri, up(e0), up(e0 * Cb), up(c2), up(Gref))]
    for gap in (half, one):
        Mq = 2000; I = arb(0)
        for j in range(1, Mq + 1):
            e = e0 * j / Mq; k = e * Cb / (1 - e * Cb); cc = Z0 / (1 - e * Tb)
            v = 2 * (cc - gap * (1 - k) / e); vu = v.upper(); I += (arb(vu) if vu > 0 else arb(0)) * e0 / Mq
        best = None
        for j in range(1, 401):
            es = e0 * j / 400; k = es * Cb / (1 - es * Cb); cc = Z0 / (1 - es * Tb); de = gap * (1 - k) - es * cc
            if de > 0:
                val = 2 * (e0 / es).log() + 1 / de
                if best is None or val.upper() < best.upper(): best = val
        Gsh = (1 + e0 * Tb) / (1 - e0 * Tb) * I.exp()
        Gg = I.exp() / (1 - e0 * Tb) * best if best is not None else None
        out.append('gap %s: Gamma %s Gamma_g %s' % (float(gap.mid()), up(Gsh), up(Gg) if Gg is not None else 'n/a'))
    l = leakc * lT1 / (1 - e0 * Tb)
    a = e0 * ((CL + e0 * l) / (1 - e0 * CL) + Za / (1 - e0 * Tb))
    out.append('leak l %s  a %s  Gamma_1 %s' % (up(l), up(a), up(1 / (1 - a)) if a.upper() < 1 else 'FAIL (a >= 1)'))
    print('\n  '.join(out))
print('total %.1fs' % (time.time() - t0))
