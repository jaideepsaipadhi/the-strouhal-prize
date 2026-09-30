"""cAe.py -- item 10: c_A on Omega_e = {r>1} under H-DtN (138), Leray projector P_e (pressure harmonic, decaying),
psi = psi_r = 0 at r = 1, decaying.  gamma_m^2 = sup ||grad pi||^2/||Delta u||^2 = m / min E(g),
E(g) = int_1^inf (g'^2 + m^2 g^2/r^2) r dr,  g(1) = 1,  int_1^inf g r^{1-m} dr = 0 (only decaying harmonics are
Green-orthogonal).  m >= 3: exact minimiser g = a r^-m + b r^{2-m}.  m = 1, 2: inf E = m (constraint escapes to
infinity) -> gamma = 1, shown by explicit minimising sequences.  Exact rationals (sympy)."""
import sympy as sp, mpmath as mp
def cA(m):
    a, b = sp.symbols('a b'); ps = [(-m, a), (2 - m, b)]
    sol = sp.solve([a + b - 1, a/sp.Integer(2*m - 2) + b/sp.Integer(2*m - 4)], [a, b])
    E = sum(sol[c1]*sol[c2]*sp.Rational(p1*p2 + m*m, -(p1 + p2)) for p1, c1 in ps for p2, c2 in ps)
    g2 = sp.Rational(m)/E
    return g2, 1/sp.sqrt(1 - g2)
print(" m   gamma^2          c_A^e")
for m in (3, 4, 5, 6, 8, 12, 20, 50, 100, 300):
    g2, c = cA(m); print(f"{m:4d}  {str(sp.nsimplify(g2)):>14s}  {float(c):.4f}")
# m = 1, 2 minimising sequences: g = r^-m on [1, L], matched tail -c on [L, L^2] (C^0 via linear ramp on [L, 2L])
mp.mp.dps = 30
def seq(m, L):
    L = mp.mpf(L)
    base = lambda r: r**(-m)
    # constraint mass from r^-m on [1,L] (+ramp approx) : M = int_1^L r^{-m} r^{1-m} dr
    M = mp.quad(lambda r: r**(1-2*m), [1, L])
    # tail -c on [2L, L^2] with int (-c) r^{1-m} = -M
    c = mp.mpf(0)
    def g(r):
        if r <= L: return base(r)
        if r <= 2*L: t = (r - L)/L; return (1-t)*base(L) + t*(-c)
        if r <= L**2: return -c
        if r <= 2*L**2: t = (r - L**2)/L**2; return -c*(1-t)
        return mp.mpf(0)
    def gp(r):
        if r <= L: return -m*r**(-m-1)
        if r <= 2*L: return (-c - base(L))/L
        if r <= L**2: return mp.mpf(0)
        if r <= 2*L**2: return c/L**2
        return mp.mpf(0)
    pts = [1, L, 2*L, L**2, 2*L**2]
    A = mp.quad(lambda r: g(r)*r**(1-m), pts)            # c = 0
    c = mp.mpf(1); B = A - mp.quad(lambda r: g(r)*r**(1-m), pts)
    c = A/B                                               # constraint exactly zero (g linear in c)
    E = mp.quad(lambda r: (gp(r)**2 + m*m*g(r)**2/r**2)*r, pts)
    con = mp.quad(lambda r: g(r)*r**(1-m), pts)
    return E, con
for m in (1, 2):
    for L in (1e2, 1e4, 1e8):
        E, con = seq(m, L); print(f"m={m} L={L:.0e}: E = {float(E):.6f} (inf target {m}), gamma^2 >= {float(m/E):.6f}, constraint residual {float(con):.1e}")
