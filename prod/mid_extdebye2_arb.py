# mid-ext-debye-fix: Theorem D2 re-evaluated in Arb ball arithmetic (python-flint), Hankel order L=26
# (DLMF 10.40.10-11 requires l >= nu - 1/2; orders used are n <= m_max+1 = 25, so l >= 24.5; L=26 >= m_max+3/2).
# Bound: |rho_3(m)|/|beta| <= |m/zeta - S1/S0 - poly(m)| + (e1+|S1/S0| e0)/(|S0|-e0), all in balls; report upper endpoints.
from flint import arb, acb, ctx
ctx.prec = 200
nu = arb("0.04"); R = arb(25); Om = arb("0.3825"); L = 26; M = 24
assert L >= (M + 1) - 0.5
def a(k, n):
    p = arb(1)
    for i in range(1, k + 1): p *= (4 * n * n - (2 * i - 1) ** 2)
    return p / (arb(8) ** k * arb.fac_ui(k))
def S_eps(n, z):
    S = sum((acb(a(k, n)) / z ** k for k in range(L)), acb(0))
    eps = 2 * abs(a(L, n)) / abs(z) ** L * (abs(arb(n * n) - arb(1) / 4) / abs(z)).exp()
    return S, eps
gmax = arb(0); hmax = arb(0)
for j in range(6):
    beta = (acb(1 / (4 * nu ** 2)) + acb(0, 1) * j * Om / nu).sqrt(); z = beta * R
    assert z.real > 0  # |ph z| <= pi/2
    g0 = -(1 + 1 / (2 * z)); g1 = -1 / (2 * z ** 2) + 1 / (2 * z ** 3); g2 = 1 / (8 * z ** 4) - 1 / (2 * z ** 5)
    wr = arb(0); we = arb(0)
    for m in range(M + 1):
        S0, e0 = S_eps(m, z); S1, e1 = S_eps(m + 1, z)
        den = abs(S0) - e0; assert den > 0
        q = S1 / S0; qerr = (e1 + abs(q) * e0) / den
        rho = abs(m / z - q - (g0 + g1 * m ** 2 + g2 * m ** 4)) + qerr
        wr = max(wr.upper(), rho.upper()); we = max(we.upper(), qerr.upper())
    ab = abs(beta).upper()
    print(j, "|beta|<=", ab.str(6, radius=False), " max_m|rho3|/|beta|<=", wr.str(5, radius=False),
          " |rho3|<=", (ab * wr).upper().str(5, radius=False), " hankel<=", we.str(3, radius=False))
    gmax = max(gmax, wr); hmax = max(hmax, (ab * wr).upper())
print("GLOBAL: max |rho3|/|beta| <=", gmax.str(5, radius=False), "  max |rho3| <=", hmax.str(5, radius=False))
