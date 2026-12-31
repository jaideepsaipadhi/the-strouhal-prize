"""922: upper bounds, with explicit remainders, of the elementary numbers of sections 7 and 8 of the paper:   C_H <= 1.278 , d_zeta <= 0.310 , d'_zeta <= 0.967 , varrho_1 <= 0.186 , I_0 <= 377 .
 Rounding: all sums have positive terms and at most 1e8 operations with relative errors 2^-53 ; every result is multiplied by 1 + 1e-7, which covers them.   usage: elementary.py
 d_zeta, d'_zeta:  G(u) = sup_v sum_i |f_i(u,v)| , u = (|x|-p)/(q-p) , v = ln(y/s1)/ln(s2/s1).  A sum of absolute values is the largest of the sums with fixed signs, and each of those is smooth on every interval of the mesh.
   So on an interval of length h the maximum over v is at most the largest value at the ends plus h^2/8 sup|d_vv| ; and G + M u^2/2 is convex if |d_uu| <= M, so G is at most the chord plus M h^2/8.  The integral of the square of the chord is exact."""
import numpy as np
from flint import arb, ctx
ctx.prec = 100
ok = True
def out(name, v, text):
    global ok; v = v * (1 + 1e-7); good = v <= float(text) * (1 - 1e-15); ok &= good; print('%-9s <= %.6f   (paper: %s)%s' % (name, v, text, '' if good else '   FALSE'))
p, q, s1, s2 = 100., 300., 20., 200.; L = np.log(s2 / s1); w = q - p
# --- C_H: the smallest eigenvalue 1/4 + om^2 of the problem -(y^2 h')' = lam h ; h = y^(-1/2) sin(om ln(s2/y)) ; condition at s1: tan(om L) = 4 om/(4 om^2 - 1).
#     There is no solution with om <= 1/2 (left side positive, right side negative) and none with lam <= 1/4 ; for 1/2 < om < pi/(2 L) the left side increases and the right side decreases.
lam = 1 / arb('1.278') ** 2; om = (lam - arb('0.25')).sqrt(); La = (arb(200) / 20).log()
good = bool(om > arb('0.5')) and bool(om * La < arb.pi() / 2) and bool((om * La).tan() < 4 * om / (4 * om ** 2 - 1)); ok &= good
print('C_H <= 1.278 : ', good, '  (tan %s < %s)' % ((om * La).tan().str(8, radius=False), (4 * om / (4 * om ** 2 - 1)).str(8, radius=False)))
# --- cut-off function: sigma5 and its derivatives on [0, 1]
S = lambda t: t ** 3 * (10 - 15 * t + 6 * t * t); S_1 = lambda t: 30 * t * t * (1 - t) ** 2; S_2 = lambda t: 60 * t * (1 - t) * (1 - 2 * t)      # |S_3| <= 60 , |S_4| <= 360 , |S_5| = 720
nu_, nv = 2000, 4000; u, v = np.linspace(0, 1, nu_ + 1), np.linspace(0, 1, nv + 1); hu, hv = 1 / nu_, 1 / nv; y = s1 * np.exp(L * v)
A, A1, A2 = 1 - S(u), S_1(u) / w, abs(S_2(u)) / w ** 2; B, B1, B2 = 1 - S(v), S_1(v) / (L * y), abs(S_1(v) / L - S_2(v) / L ** 2) / y ** 2
def integral(f2, M, c0):
    """2 p c0^2 + 2 w int_0^1 G^2 du , G = values at the nodes of u (bounds of the sup over v) , |d_uu| <= M"""
    a = f2 + M * hu ** 2 / 8; return 2 * p * c0 ** 2 + 2 * w * hu * ((a[:-1] ** 2 + a[:-1] * a[1:] + a[1:] ** 2) / 3).sum()
# d'_zeta: f = y |A2| B + 2 |A1| y |B1| + A y |B2|   as functions of v: y B , y B1 = S'/L , y B2 = (S'/L - S''/L^2)/y
yB_vv = 200 * (L ** 2 * 1 + 2 * L * 1.875 + 5.774); B1_vv = 60 / L; B2_vv = (60 / L + 360 / L ** 2 + 2 * L * (5.774 / L + 60 / L ** 2) + L ** 2 * (1.875 / L + 5.774 / L ** 2)) / s1            # sup of |d_vv| of the three factors
Mv = 5.774 / w ** 2 * yB_vv + 2 * 1.875 / w * B1_vv + B2_vv; Mu = 360 / w ** 2 * 200 + 2 * 60 / w * 1.875 / L + 5.774 * (1.875 / L + 5.774 / L ** 2) / s1
G = np.array([(A2[i] * y * B + 2 * A1[i] * y * B1 + A[i] * y * B2).max() for i in range(nu_ + 1)]) + Mv * hv ** 2 / 8; c0 = (y * B2).max() + B2_vv * hv ** 2 / 8
G = np.maximum(G, A2 * s1)                                                                                # y < s1: only y |A2|
out("d'_zeta", integral(G, Mu, c0) ** .5, '0.967')
# d_zeta: |grad zeta|^2 = (A1 B)^2 + (A B1)^2 ; G^2 = sup_v is treated directly: G^2 + M u^2/2 is convex
f_vv = 1.875 ** 2 * (2 * 1.875 ** 2 + 2 * 5.774) / w ** 2 + 2 * ((5.774 / L + 1.875) ** 2 + 1.875 / L * (60 / L + 2 * 5.774 + 1.875 * L)) / s1 ** 2                    # sup |d_vv ((A1 B)^2 + (A B1)^2)|
f_uu = 2 * (5.774 ** 2 + 1.875 * 60) / w ** 2 + 2 * (1.875 ** 2 + 5.774) * (1.875 / L / s1) ** 2
G2 = np.array([((A1[i] * B) ** 2 + (A[i] * B1) ** 2).max() for i in range(nu_ + 1)]) + f_vv * hv ** 2 / 8; G2 = np.maximum(G2, A1 ** 2); a = G2 + f_uu * hu ** 2 / 8; c2 = (B1 ** 2).max() + f_vv * hv ** 2 / 8
out('d_zeta', (2 * p * c2 + 2 * w * hu * ((a[:-1] + a[1:]) / 2).sum()) ** .5, '0.310')
# --- varrho_1: (int sup_y theta_1 g^2 dx)^(1/2) , g = 20/(2 pi d) for x < 0 or |y| >= x/4 , 20/(pi (x-300)) in the cone |y| < x/4 (the factor 1 + 1e-10 of Lemma 5.1 (iv) is covered by the last factor).  Cells in (x, y) ; theta_1 increases with r , the bounds of the kernel decrease with the distance d to the box |x| < 300 , |y| < 200 , and with x
R1 = 1400.
def th1(r): return 1 - np.cos(np.pi / 2 * S(np.clip(np.log(np.maximum(r, 1e-9) / R1) / np.log(3.), 0, 1))) ** 4
def row(x0, x1, sg, ny=3000):
    """sup over y of theta_1 g^2 for sg x in (x0, x1), 0 <= x0 < x1"""
    ylo = np.sqrt(max(R1 ** 2 - x1 ** 2, 0.)); yy = ylo + (4300. - ylo) * np.linspace(0, 1, ny + 1) if ylo < 4300 else np.array([0., 1.]); a, b = yy[:-1], yy[1:]
    d = np.hypot(np.maximum(x0 - 300, 0), np.maximum(a - 200, 0)); T = th1(np.hypot(x1, b)); far = np.hypot(np.maximum(x0 - 300, 0), 4100.); g = 400 / (2 * np.pi) ** 2 / d ** 2 * T
    if sg > 0: g = np.where(b >= x0 / 4, g, 0.)                                                            # outside of the cone |y| < x/4
    s = max(g.max(), 400 / (2 * np.pi) ** 2 / far ** 2)
    if sg > 0 and x1 * np.sqrt(17) / 4 > R1: s = max(s, 400 / np.pi ** 2 / (x0 - 300) ** 2 * th1(x1 * np.sqrt(17) / 4 * (1 + 1e-15)))
    return s
X = 1e6; g1 = np.concatenate([np.linspace(0, 1300, 1301), np.linspace(1300, 6000, 4701)[1:], np.geomspace(6000, X, 6001)[1:]]); tot = 0.
for sg in (1, -1): tot += sum(row(a, b, sg) * (b - a) for a, b in zip(g1[:-1], g1[1:]))
tot += 400 / np.pi ** 2 / (X - 300) + 400 / (2 * np.pi) ** 2 / (X - 300)
out('varrho_1', tot ** .5, '0.186')
# --- I_0 = int w0(max(|x|, R1))^-2 dx: w0 increases, upper sum ; beyond X: w0 >= w0(X) (x/X)^0.8
w0 = lambda r: .2 * (.676 * 4.25 + 20 * ((r / 400) ** .8 - 1 - .8 * np.log(r / 400))); r = np.geomspace(R1, 1e9, 400001)
out('I_0', 2 * R1 / w0(R1) ** 2 + 2 * (np.diff(r) / w0(r[:-1]) ** 2).sum() + 2 * 1e9 / (.6 * w0(1e9) ** 2), '377')
print('ALL TRUE' if ok else 'NOT TRUE')
