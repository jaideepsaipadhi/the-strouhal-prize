"""922: the last inequality once more, in ball arithmetic, typed from the text of the paper (Sections 4 to 9) and in its notation.  Every printed number is an upper bound.
 For each of the 500 intervals of mu a number X is found in floating point ; in ball arithmetic it is checked that (right side of Lemma 7.4)(X) <= X.  Since the right side is concave and increasing, X >= X_* follows.
 usage: last_arb.py"""
from flint import arb, ctx
import math
ctx.prec = 100
A = lambda s: arb(s)
up = lambda x: float(x.mid()) + float(x.rad()) if not isinstance(x, float) else x
third = lambda x: x.root(3)
eta, nu, C0, d0 = A('0.3'), A('0.04'), A('0.002'), A('0.2')
Om = A('0.38316072647')
t = dict(zip(range(1, 20), map(A, '811 5.54 5.37 4.87 0.153 0.060 10.2 2.34 25020 277 1.115e7 5.17e5 22.3 1.45 1.55e6 1.11e5 553 829 5.70e7'.split())))
T = {k: v.sqrt() for k, v in t.items()}
z4, supX, D, D2, E, Ce, j2, R = map(A, '228.7 90.1 6.72 3480 12.1 22.2 32.5 0.1374'.split())
o1, o2, su1, su2, dz, dz1, CH, rho1 = map(A, '0.0123 0.0037 0.135 0.0027 0.310 0.967 1.278 0.186'.split())
p, q, GN, c16 = A(100), A(300), A('0.17093'), A('1.6')
r1X, r2X = A(12441), A('1.9e8')
cW = 1 / (eta * nu).sqrt()
I0 = A(377)


def eps0(r):
    w = (r / 400) ** A('0.8')
    return 20 * (w - 1 - A('0.8') * (r / 400).log()) if up(r) > 400 else A(0)


def w0(r):
    e = A('4.25') - 4 * max(1 - float(r.mid()) / 120.2215, 0) ** 2          # eps(r) for r > 100 (the first factor g of the definition is below 1e-1000)
    return d0 * (A('0.676') * e + eps0(r))


def I1(rho, n=3000, top=1e12):
    """2/w0(rho) + 2 int_rho^inf dx/(x w0(x)): upper sum of a decreasing function ; beyond rho*top: w0 grows at least like x^0.7"""
    h = A(top).log() / n
    s = A(0)
    f = (h).exp()
    x = rho
    for _ in range(n):
        s += h / w0(x)
        x = x * f
    return 2 / w0(rho) + 2 * s + 2 / (A('0.7') * w0(x))


J1, J2 = I1(r1X), I1(r2X)


def terms(mu, s, X):
    G = (X / nu).sqrt()
    Gs = A('1.02') + 2 * E * s
    VW = (eta * X + C0 * (j2 * mu) ** 2).sqrt()
    Tg = (eta * nu).sqrt() * Gs
    F1 = ((2 * t[1]).sqrt() + (p + q).sqrt() * (T[3] + CH * T[4]) + 2 * (2 * (q - p) * t[5]).sqrt() + 4 * (q * t[6]).sqrt() + A(8).sqrt() * o2 * j2) * mu + 2 * (Tg + nu * G) * (dz + dz1)      # 923: 8^(1/2) and not 2, because the L2 norms of two functions add only up to the factor 2^(1/2)
    F2 = ((2 * (q - p) * t[2]).sqrt() + 2 * (2 * q * t[6]).sqrt() + 2 * o2 * j2) * mu + 2 * (Tg + nu * G) * dz
    T1 = (T[9] + 2) * mu
    T1y = 2 * (su1 + su2) * G + (T[10] + 2 * T[6] + 1) * mu + A('0.01') * G
    T0 = (T[7] + A('1.7') + (2 * t[8]).sqrt() + A(2).sqrt() * o1 * j2) * mu + Tg
    L = T0 / (2 * nu).sqrt() + (T1 * T1y).sqrt() / 2 + A('0.031')
    H1, H2 = F1 + A('1.26') * mu, F2 + A('0.06') * mu
    M1, M2, S2 = H1 + H2 / 2 + L, (H1 + H2) / 2 + L, rho1 * (F1 + F2) + L + A('1.4') * mu
    return G, Gs, VW, M1, M2, S2


def rhs(mu, s, X):
    G, Gs, VW, M1, M2, S2 = terms(mu, s, X)
    return A('36.35') * mu ** 2 + A('1.02') * VW + 2 * s * Ce * mu + A('0.01') * S2 + A('3e-4') * G


def bounds(mu, s):
    X = 40.
    for _ in range(200):
        X = up(rhs(mu, s, A(X)))
    X = A(X * (1 + 1e-9) + 1e-12)
    assert bool(rhs(mu, s, X) <= X)
    G, Gs, VW, M1, M2, S2 = terms(mu, s, X)
    P = 2 * arb.pi() / Om
    Mc = (A('2.31') * j2 + T[18]) * mu
    V4 = (GN * ((j2 * mu) ** 2 + 2 * P * (Mc * G + Gs * VW))).sqrt() * G
    g = GN.sqrt()
    La, Lb = g * T[11] * mu * (G + T[13] * mu), g * T[12] * mu * (G + T[14] * mu)
    Lab = g * (T[11] * T[12]).sqrt() * mu * (G ** 2 / 2 + G * mu * (t[13] + t[14]).sqrt() + T[13] * T[14] * mu ** 2).sqrt()
    L1 = g * (t[15] + t[16]).sqrt() * mu * (G + T[17] * mu)
    E1, E2, E4 = 2 * cW * z4 ** 2 * s ** 2, 2 * cW * s * (supX * j2 + T[19]) * mu, cW * V4 / 2
    E3 = 2 * cW * s * (2 * (M1 + M2) * (A('2.07') / r1X.sqrt() + 103 / r2X.sqrt()) + A('1.7') * S2)
    B1, B2, B3 = cW * L1 / 2, cW * (Lab + Lb / 2), cW * (M1 + M2 / 2) * S2
    B4 = cW * ((La + Lb) * V4 + (M1 ** 2 + S2 ** 2) * j2 * mu * G).sqrt()
    Q1 = c16.sqrt() * ((La ** 2 / w0(A(250)) + M1 ** 3 * G * I0.sqrt()).sqrt() + 4 * s * M1 * (A('18.7') ** 2 * J1 + 44 ** 2 * J2).sqrt())
    D1, D3 = 4 * D2 / C0.sqrt() * s ** 2, 2 * D * s / Om * (Gs + cW * (nu * G + j2 * mu + Mc))
    V = E1 + E2 + E3 + E4 + (((B1 ** 2 + B2 ** 2 + B3 ** 2).sqrt() + A('0.03').sqrt() * Q1) ** 2 + B4 ** 2).sqrt()
    N = ((V ** 2 + Q1 ** 2 + D1 ** 2).sqrt() + D3) / A('0.95').sqrt()
    # Remark 8.2
    Vg = E1 + E2 + E3 + E4 + 2 * cW * A('18.7') * s * M1 * (2 + 2 * A(3).log()).sqrt() + (B1 ** 2 + (cW * (La + Lb) / 2) ** 2 + B3 ** 2 + B4 ** 2).sqrt()
    Ng = (Vg ** 2 + D1 ** 2).sqrt() + D3
    a6, A6 = third(M1 ** 2 * G), third((A('1.7') * s) ** 2 * 5 * s)
    ka = 4 * A('2.69') / 1400 * T[11] * mu                                   # |grad theta_1  a / theta_1^(1/2)|_2 <= 4 * 2.69/R1 |kappa a|_2
    kA = 4 * A('1.875') / A(3).log() / r1X * (6 * r1X).sqrt() * A('1.7') * s  # 4 |grad theta_2 A|_2
    H3 = a6 ** 2 + 4 * a6 * A6
    H4 = 2 * a6 * G + a6 * ka + 4 * (a6 * 5 * s + A6 * G) + a6 * kA
    H5 = 2 * M1 * G + M1 * ka + 4 * (M1 * 5 * s + A('1.7') * s * G) + M1 * kA
    return [up(v) for v in (N, Ng, H3, H4, H5)]


if __name__ == '__main__':
    n, best, at = 500, [0.] * 5, [0.] * 5
    for i in range(n):
        a, b = A(i) / n, A(i + 1) / n
        s = A('0.5') if i < n / 2 <= i + 1 or i + 1 == n / 2 else ((a * (1 - a)).sqrt() if i >= n / 2 else (b * (1 - b)).sqrt())
        v = bounds(b, s)
        for j in range(5):
            if v[j] > best[j]:
                best[j], at[j] = v[j], (i + 1) / n
    print('for all mu:  N <= %.6g (at mu = %.3f) ; N_g <= %.6g ; |H\'|_3 <= %.4g , |grad H\'|_3/2 <= %.4g , |..|_L2L1 <= %.4g' % (best[0], at[0], *best[1:]))
    F, N, Ng = A('2.04e-7'), A('6.52e5'), A('6.93e5')
    b = N / (1 - R) ** 2
    phi = (1 - (1 - 4 * b * F).sqrt()) / (2 * b)
    f1 = phi / (1 - R)
    print('with N = 6.52e5:  b <= %.5g , 4 b F <= %.5f , phi <= %.5g , phi_1 <= %.5g' % (up(b), up(4 * b * F), up(phi), up(f1)))
    ok = [best[0] <= 6.52e5, best[1] <= 6.93e5, best[2] <= 1.9e4, best[3] <= 1.4e4, best[4] <= 2.6e4, bool(F + Ng * f1 ** 2 <= A('1.02') * phi), bool(A('1.9e4') * f1 <= A('0.007')), bool(A('1.4e4') * f1 <= A('0.005')), bool(A('2.6e4') * f1 <= A('0.01')), bool(4 * b * F < 1)]
    print('all statements of Proposition 8.1, Remark 8.2 and Section 9:', 'TRUE' if all(ok) else 'FALSE %s' % ok)
