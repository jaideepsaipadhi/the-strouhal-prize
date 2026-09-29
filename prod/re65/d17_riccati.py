"""D17 BY THE RICCATI IDENTITY -- a closed-form certified bound on the outer-row truncation.

Brute-force ball arithmetic cannot certify res_m ~ 1e-9: it is a difference of O(1200) terms, and any
ball in z is destroyed by that cancellation (d17_arb.py demonstrated exactly this: nonsense bounds).
So cancel the large terms EXACTLY, by hand:

  y := z K_m'/K_m satisfies y' = z + (m^2 - y^2)/z   (from Bessel's equation, exact, complex z).
  res_m := y + z + 1/2 + A/z,   A = (4m^2-1)(1-1/z)/8.
Substituting, all O(z), O(1), O(1/z), O(1/z^2) terms cancel identically, leaving the exact ODE
  res' = a(z) res - res^2/z + E_m(z),   a = 2(1 + 1/(2z) + A/z^2),
with E_m an explicit rational function (computed symbolically below; leading order ~ m^4/z^3).

LEMMA (D17). Along the horizontal ray s = z + tau, tau >= 0, with Re a(s) >= 2(1-th) > 0 and
|res(s)| -> 0 as tau -> infinity (Hankel), res is the UNIQUE decaying solution (homogeneous solutions
grow like e^{2 tau}), so res(z) = -INT_0^inf exp(-INT_0^tau a) [E - res^2/s] dtau and
      |res_m(z)| <= rho := (sup_{ray}|E_m| + rho^2/|z|) / (2(1-th)),
closed by the smaller root of the quadratic (continuity/bootstrap from infinity). Everything on the right
is an explicit rational bound in |z| -- no Bessel function is evaluated.
Sanity check: the bound is compared with high-precision POINT values of res_m from arb.
"""
import sympy as sp, math
from flint import acb, ctx
ctx.prec = 200

z, m = sp.symbols('z m')
A = (4*m**2 - 1)*(1 - 1/z)/8
res = sp.Symbol('res')
y = -z - sp.Rational(1, 2) - A/z + res
# res' = y' - d/dz(-z - 1/2 - A/z)  with y' = z + (m^2 - y^2)/z
rhs = sp.expand(z + (m**2 - y**2)/z + 1 + sp.diff(A/z, z))
a_coef = sp.simplify(sp.diff(rhs, res).subs(res, 0))
E = sp.simplify(rhs.subs(res, 0))
quad = sp.simplify(sp.diff(rhs, res, 2)/2)
print("a(z)      =", sp.factor(a_coef))
print("res^2 coef=", quad)
E_poly = sp.expand(sp.simplify(E*z**5))
print("E_m(z)*z^5 =", sp.collect(E_poly, z))
coeffs = sp.Poly(E_poly, z).all_coeffs()     # highest power first; E = sum c_j z^{j-5}

def Ebound(mm, zabs):
    """|E_m(z)| <= sum |c_j| |z|^{j-5}, valid for all |z| >= zabs (every power is negative)."""
    cs = [abs(float(c.subs(m, mm))) for c in coeffs]
    deg = len(cs) - 1
    return sum(c*zabs**(deg - i - 5) for i, c in enumerate(cs))

def theta(mm, zabs):
    Am = (4*mm*mm - 1)*(1 + 1/zabs)/8
    return 1/(2*zabs) + abs(Am)/zabs**2

def certified(mm, zabs):
    th = theta(mm, zabs); c = 2*(1 - th)
    e = Ebound(mm, zabs)
    disc = c*c - 4*e/zabs
    if th >= 1 or disc <= 0: return float('inf')
    return (c - math.sqrt(disc))/(2/zabs)          # smaller root of rho^2/|z| - c rho + e = 0

def res_point(mm, zc):
    zz = acb(zc.real, zc.imag)
    r = zz*(-zz.bessel_k(abs(mm - 1), scaled=True)/zz.bessel_k(mm, scaled=True) - acb(mm)/zz) \
        + zz + acb(0.5) + acb(4*mm*mm - 1)*(1 - 1/zz)/(8*zz)
    return abs(complex(r))

print("\nsanity: certified bound vs high-precision point value, z = 1200 + 40i")
for mm in (0, 2, 8, 16, 32):
    zc = complex(1200, 40)
    print("   m=%2d   point |res| = %.3e    certified bound = %.3e" % (mm, res_point(mm, zc), certified(mm, abs(zc))))

print("\nCERTIFIED D17 over the orbit parameter set: Re in [46,51], lam_e = i k Om, Om in [0.34,0.42], k=0..4")
print("(|z| is minimised at the smallest Re; along the ray |s| >= |z| so sup|E| is attained at s = z)")
for R in (48.0, 100.0):
    lam = 46.0/4
    zmin = R*lam                                   # |mu| >= lam for lam_e on the imaginary axis
    worst = max(certified(mm, zmin) for mm in range(0, 33))
    print("  R_n = %5.0f   |z| >= %.1f   sup_{|m|<=32} |res_m| <= %.3e    (m=0: %.2e, m=32: %.2e)"
          % (R, zmin, worst, certified(0, zmin), certified(32, zmin)))
