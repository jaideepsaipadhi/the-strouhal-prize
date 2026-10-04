# agrp_T0_even.py -- same as agrp_T_rigorous.py but for the S-symmetric (even) operator T0 g = G g - G' int_0^eta g on H_e
# (T0 = P_e T on H_e; only the phi_0 column changes: T0 phi_0 = G^2 - sqrt(pi) G' erf(eta/2)).
# original header: (ball arithmetic, python-flint/arb).
# T g = G g - G' F,  F = int_{-inf}^eta g,  G = exp(-eta^2/4),  H = L^2(exp(eta^2/4) d eta).
# Basis phi_n = d^n G (orthogonal in H and in D~), x = eta/sqrt2, phi_n = c_n He_n(x) e^{-x^2/2}, c_n = (-1/sqrt2)^n.
# Exact formulas used (proved in A_GROUP_PROOF.md round 3):
#   T phi_n = G phi_n - G' phi_{n-1} (n>=1), T phi_0 = G^2 - G' F0, F0 = sqrt(pi)(1+erf(eta/2)); T phi_1 = 0
#   (T g)' = G g' - G'' F ;  T* u = G u + G int_eta^inf (s/2) u ;  T* phi_m = 2 G phi_m + (m/2) G phi_{m-2} (m != 1)
#   T* phi_1 = 2 G phi_1 - (sqrt(pi)/2) G erfc(eta/2)
# Block bound ||K|| <= ||[[a,b],[c,d]]||: a=||PKP||, b=||PKQ||, c=||QKP|| via exact Gram matrices (Schur complements),
# d=||QKQ|| via multiplication norm + Hilbert-Schmidt tail of the Volterra part.
# All lambda_max bounds certified by a ball LDL^T of (mu I - M).
import sys
import numpy as np
from flint import arb, acb, arb_poly, arb_mat, ctx
ctx.prec = 300
NN = int(sys.argv[1]) if len(sys.argv) > 1 else 40   # modes 0,2,...,NN-2 kept; first excluded even index = NN (NN even)
NN += NN % 2
IDX = list(range(0, NN, 2)); N = len(IDX)
pi = arb.pi(); s2 = arb(2).sqrt(); spi = pi.sqrt(); half = arb(1) / 2; q = arb(1) / 4; is2 = 1 / s2
X = arb_poly([0, 1])
He = [arb_poly([1]), X]
for n in range(1, NN + 3): He.append(X * He[n] - n * He[n - 1])
c = [(-is2) ** n for n in range(NN + 3)]
GH = [(k + half).gamma() for k in range(2 * NN + 10)]
def gint(p, a):  # int_R p(x) e^{-a x^2} dx (exact moments)
    co = p.coeffs(); s = arb(0)
    for k in range(0, len(co), 2):
        s += co[k] * GH[k // 2] / a ** (k // 2 + half)
    return s
def ipH_pp(u, v): return s2 * gint(u[0] * v[0], u[1] + v[1] - half)   # u=(p,a): p(x)e^{-a x^2}
def intd(u): return s2 * gint(u[0], u[1])
def phi(n): return (c[n] * He[n], half)
nrm2 = [s2 * arb(2) ** (-n) * arb(n).fac() * (2 * pi).sqrt() for n in range(NN + 2)]
one = arb(1)
def Tphi(n): return (c[n] * He[n] + X * is2 * c[n - 1] * He[n - 1], one)
def dTphi(n): return (c[n + 1] * He[n + 1] - (X * X - 1) * half * c[n - 1] * He[n - 1], one)
def Tstar(m):
    p = 2 * c[m] * He[m]
    if m >= 2: p = p + arb(m) / 2 * c[m - 2] * He[m - 2]
    return (p, one)
def ev(u):
    p, a = u
    return lambda z: p(z * is2) * (-(z * z) * a / 2).exp()
def F0(z): return spi * (1 + (z / 2).erf())
def T0(z): return (-(z * z) / 2).exp() + z / 2 * (-(z * z) * q).exp() * spi * (z / 2).erf()
def dT0(z): return -z / 2 * (-(z * z) / 2).exp() - (z * z / 4 - half) * (-(z * z) * q).exp() * spi * (z / 2).erf()
def Ts1(z): return -z * (-(z * z) / 2).exp() - spi / 2 * (-(z * z) * q).exp() * (1 - (z / 2).erf())
Lc = 60
def quadH(f, g):  # <f,g>_H on [-Lc,Lc] + tail ball (integrands <= poly*e^{-eta^2/4}*4pi; tail < 1e-300)
    v = acb.integral(lambda z, a: (z * z * q).exp() * f(z) * g(z), -Lc, Lc, rel_tol=arb(2) ** -120).real
    return v + arb(0, arb(10) ** -300)
def ip(fi, fj):
    if fi[0] is None and fj[0] is None: return ipH_pp(fi[1], fj[1])
    fa = fi[0] if fi[0] is not None else ev(fi[1]); fb = fj[0] if fj[0] is not None else ev(fj[1])
    return quadH(fa, fb)
TP = [(T0, None) if n == 0 else (None, Tphi(n)) for n in IDX]
dTP = [(dT0, None) if n == 0 else (None, dTphi(n)) for n in IDX]
TS = [(None, Tstar(m)) for m in IDX]
Iint = [2 * (2 * pi).sqrt() if n == 0 else 2 * intd((c[n] * He[n], one)) for n in IDX]   # int T phi_n = 2 int G phi_n
A = arb_mat(N, N)
for i, m in enumerate(IDX):
    for j, n in enumerate(IDX):
        if n >= 1: v = ipH_pp(phi(m), Tphi(n))
        else: v = ipH_pp(Tstar(m), phi(0))
        A[i, j] = v / (nrm2[m] * nrm2[n]).sqrt()
lam = [arb(max(n, 1)) / 2 for n in IDX]
nrmI = [nrm2[n] for n in IDX]
def gram(F):
    Gm = arb_mat(N, N)
    for i in range(N):
        for j in range(i, N):
            Gm[i, j] = ip(F[i], F[j]) / (nrmI[i] * nrmI[j]).sqrt(); Gm[j, i] = Gm[i, j]
    return Gm
GT = gram(TP); GS = gram(TS)
GD = arb_mat(N, N)
for i in range(N):
    for j in range(i, N):
        v = ip(dTP[i], dTP[j]) - half * GT[i, j] * (nrmI[i] * nrmI[j]).sqrt() + Iint[i] * Iint[j] / (4 * spi)
        GD[i, j] = v / (nrmI[i] * nrmI[j]).sqrt(); GD[j, i] = GD[i, j]
def lmax_up(M):
    Mf = np.array([[float(M[i, j].mid()) for j in range(N)] for i in range(N)])
    e = float(np.linalg.eigvalsh((Mf + Mf.T) / 2)[-1])
    for fac in (1e-12, 1e-9, 1e-6, 1e-3):
        mu = arb(e + fac * max(1.0, abs(e)))
        R = [[(mu if i == j else 0) - M[i, j] for j in range(N)] for i in range(N)]
        ok = True
        for k in range(N):
            if not R[k][k] > 0: ok = False; break
            for i in range(k + 1, N):
                f = R[i][k] / R[k][k]
                for j in range(k + 1, N): R[i][j] -= f * R[k][j]
        if ok: return mu
    raise RuntimeError('lambda_max certificate failed')
def sq_up(x): x = arb(x.upper()); return (x if x > 0 else arb(0)).sqrt()
def blocknorm(a, b, cc, d):
    s = a * a + b * b + cc * cc + d * d; p = a * d - b * cc
    return ((s + (s * s - 4 * p * p).sqrt()) / 2).sqrt()
At = A.transpose()
Lh = arb_mat(N, N); Lhi = arb_mat(N, N)
for i in range(N): Lh[i, i] = lam[i].sqrt(); Lhi[i, i] = 1 / lam[i].sqrt()
# refined block bound (no matrix square roots):
# ||Kx||^2 <= u^T[A^T A + (1+th) C_G + A^T B_G A / rho] u + t^2 [beta^2 + rho + (1+1/th) d^2],  u = P x, t = ||Q x||,
# where C_G = (QKP)^*(QKP) (exact Gram), B_G >= (PKQ)(PKQ)^* (exact Gram or PSD upper bound), beta^2 = lmax(B_G), d >= ||QKQ||.
def refined(A_, CG, BG, d, tag):
    beta2 = lmax_up(BG); best = None
    for th in [arb(k) / 20 for k in range(4, 61, 2)]:
        for rho in [arb(k) / 20 for k in range(1, 41)]:
            second = beta2 + rho + (1 + 1 / th) * d * d
            if best is not None and second.upper() > best: continue
            M = A_.transpose() * A_ + CG * (1 + th) + A_.transpose() * BG * A_ * (1 / rho)
            first = lmax_up(M)
            val = max(float(arb(first.upper()).mid()), float(arb(second.upper()).mid()))
            if best is None or val < best: best = val; arg = (th, rho, first, second)
    th, rho, first, second = arg
    bound = sq_up(arb(max(first.upper(), second.upper())))
    print(tag, 'NN', NN, 'theta', th.mid(), 'rho', rho.mid(), 'first', first.upper(), 'second', second.upper(), ' => <=', bound.upper(), flush=True)
    return bound
g1 = lambda z: -z / 2 * (-(z * z) * q).exp() * spi * (z / 2).erf()
g2 = lambda z: (z * z / 4 - half) * (-(z * z) * q).exp() * spi * (z / 2).erf()
nG1 = [quadH(g1, g1) if n == 0 else s2 * gint((X * is2 * c[n - 1] * He[n - 1]) * (X * is2 * c[n - 1] * He[n - 1]), arb(3) / 2) for n in IDX]
nG2 = [quadH(g2, g2) if n == 0 else s2 * gint(((X * X - 1) * half * c[n - 1] * He[n - 1]) * ((X * X - 1) * half * c[n - 1] * He[n - 1]), arb(3) / 2) for n in IDX]
HS1e = acb.integral(lambda z, a: z * z / 4 * (-(z * z) * q).exp() * spi * (z / 2).erf(), 0, 60).real + arb(0, arb(10) ** -300)
HS2e = acb.integral(lambda z, a: (z * z / 4 - half) * (z * z / 4 - half) * (-(z * z) * q).exp() * spi * (z / 2).erf(), 0, 60).real + arb(0, arb(10) ** -300)
hs1 = HS1e - sum([nG1[i] / nrmI[i] for i in range(N)])     # ||k1 Q||_HS^2,  k1 g = G'F,  ||k1||_HS^2 = pi
hs2 = HS2e - sum([nG2[i] / nrmI[i] for i in range(N)])     # ||k2 Q||_HS^2,  k2 g = G''F, ||k2||_HS^2 = pi
QG2 = (4 * pi / 3).sqrt() - sum([intd((c[n] * He[n], one)) * intd((c[n] * He[n], one)) / nrm2[n] for n in IDX])
dT = 1 + sq_up(hs1)
Tbar = refined(A, GT - At * A, GS - A * At, dT, '||T||')
AS = Lh * A * Lhi
dS = (1 + arb(1) / NN).sqrt() + (arb(2) / NN).sqrt() * (sq_up(hs2) + sq_up(QG2) / pi.root(4))
CT = refined(AS, Lhi * (GD - At * Lh * Lh * A) * Lhi, Lh * (GS - A * At) * Lh * (arb(2) / NN), dS, 'C_T')
print('HS1e', HS1e, 'HS2e', HS2e)
print('d_T', dT.upper(), 'd_S', dS.upper(), 'hs1', hs1.upper(), 'hs2', hs2.upper(), 'QG2', QG2.upper())
# rigorous LOWER bounds (Rayleigh quotients of the compressions, which are <= the true norms)
def lower(A_):
    Af = np.array([[float(A_[i, j].mid()) for j in range(N)] for i in range(N)])
    v = np.linalg.svd(Af)[2][0]; va = arb_mat([[arb(float(x))] for x in v])
    Av = A_ * va; num = sum([Av[i, 0] * Av[i, 0] for i in range(N)]); den = sum([va[i, 0] * va[i, 0] for i in range(N)])
    return (num / den).sqrt().lower()
print('lower bounds: ||T|| >=', lower(A), '  C_T >=', lower(AS))
