"""asm_nk_check.py - rigorous NK / radii-polynomial check (mpmath iv, outward rounding).
Setting: F quadratic-or-C2 on X, A ~ DF(xbar)^-1 approx, ||I - A DF(xbar)|| <= Z0,
||DF(x)-DF(y)|| <= Lip ||x-y||.  Y = ||A|| ||F(xbar)||, Z2 = ||A|| Lip.
p(r) = Y - (1-Z0) r + (Z2/2) r^2.  If p(r0)<0 for some r0 then unique zero in B(xbar,r0)
(uniqueness on B(xbar,r*) for any r*<(1-Z0)/Z2).  |Om-Om_bar| <= r0/Om_weight.
St = St_scale*Om/(2 pi).  Inputs are decimal STRINGS (converted to tight intervals).
Usage: python3 asm_nk_check.py inputs.json"""
import json, sys
from mpmath import iv, mpf
iv.dps = 40
def I(s): return iv.mpf(str(s))   # string -> enclosing interval
d = json.load(open(sys.argv[1]))
F, A, L, Z0 = I(d["residual_F"]), I(d["A_norm"]), I(d["Lip_DF"]), I(d["Z0"])
Y, Z2 = A*F, A*L
one = iv.mpf(1)
if not (one - Z0).a > 0: sys.exit("FAIL: Z0 >= 1")
disc = (one-Z0)**2 - 2*Z2*Y
print("Y   =", Y.b, " Z2 =", Z2.b, " 1-Z0 =", (one-Z0).a)
print("disc lower =", disc.a)
if not disc.a > 0: sys.exit("FAIL: discriminant not positive -> NK does not close")
# candidate radius (float guess), then rigorous verification p(r0) < 0
rmin_est = (one-Z0 - iv.sqrt(disc))/Z2
r0 = I(str(mpf(rmin_est.b)*(1+mpf('1e-6'))))
p = Y - (one-Z0)*r0 + Z2/2*r0**2
print("r0  =", r0.b, " p(r0) upper =", p.b, " ->", "VERIFIED p(r0)<0" if p.b < 0 else "FAIL")
if not p.b < 0: sys.exit(1)
rstar = (one-Z0)/Z2
print("uniqueness radius < (1-Z0)/Z2 =", rstar.a)
print("margin: 2*Z2*Y/(1-Z0)^2 =", (2*Z2*Y/(one-Z0)**2).b, "(must be <1)")
w = I(d.get("Om_weight","1")); Om = I(d["Om_bar"]); dO = r0/w
OmI = iv.mpf([(Om-dO).a, (Om+dO).b])
St = I(d.get("St_scale","1"))*OmI/(2*iv.pi)
print("Om in", OmI); print("St in", St)
# binding input: sensitivity of log(margin): Y and Z2 enter linearly, (1-Z0) squared
print("binding: margin ~ ||A||^2 * Lip * ||F|| /(1-Z0)^2 ; ||A|| enters squared ->",
      "largest factor:", max([("A_norm^2",float((A*A).b)),("Lip",float(L.b)),("residual_F",float(F.b))],key=lambda t:t[1]))
