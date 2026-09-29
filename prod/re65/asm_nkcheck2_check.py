"""asm_nkcheck2_check.py - NK radii-polynomial checker (item asm-nk-check2). mpmath iv, outward rounding.
NEW file; asm_nk_check.py and the pre-existing asm_nk_check2.py are left untouched.
REQUIRED inputs (no defaults; JSON key or --key=value CLI override, strings):
  A_norm, Lip_DF, Z0, Om_bar, r_star, St_scale, Om_weight, and residual_F and/or AF_bound.
  r_star = radius on which ||DF(x)-DF(xbar)|| <= Lip ||x-xbar|| holds (H4).
Y = min(AF_bound, ||A||*||F||) (the direct bound on ||A F(xbar)|| is used when given and smaller).
Z2 = ||A|| Lip.  p(r) = Y - (1-Z0) r + Z2 r^2/2.
Checks (all interval): p(r0)<0, r0<=r_star, Z0+Z2*r0<1. Prints uniqueness radius min(r_star,(1-Z0)/Z2).
A injectivity is NOT checked. Usage: python3 asm_nkcheck2_check.py in.json [--St_scale=2 ...]"""
import json, sys
from mpmath import iv, mpf
iv.dps = 40
def I(s): return iv.mpf(str(s))
d = json.load(open(sys.argv[1]))
for a in sys.argv[2:]:
    k, v = a.lstrip("-").split("=", 1); d[k] = v
req = ["A_norm", "Lip_DF", "Z0", "Om_bar", "r_star", "St_scale", "Om_weight"]
miss = [k for k in req if k not in d]
if miss: sys.exit("FAIL: missing required inputs (no defaults): %s" % miss)
if "residual_F" not in d and "AF_bound" not in d: sys.exit("FAIL: need residual_F or AF_bound")
A, L, Z0, rs = I(d["A_norm"]), I(d["Lip_DF"]), I(d["Z0"]), I(d["r_star"])
one = iv.mpf(1); ok = True
Yp = A*I(d["residual_F"]) if "residual_F" in d else None
Yd = I(d["AF_bound"]) if "AF_bound" in d else None
direct = Yd is not None and (Yp is None or Yd.b <= Yp.b)
Y = Yd if direct else Yp; Z2 = A*L
print("Y source:", "direct AF_bound" if direct else "||A||*||F||", " Y<=", Y.b, " Z2<=", Z2.b)
if not (one-Z0).a > 0: sys.exit("FAIL: Z0 >= 1")
disc = (one-Z0)**2 - 2*Z2*Y
if not disc.a > 0: sys.exit("FAIL: discriminant not positive -> NK does not close")
r0 = I(str(mpf(((one-Z0-iv.sqrt(disc))/Z2).b)*(1+mpf('1e-6'))))
p = Y - (one-Z0)*r0 + Z2/2*r0**2
c = p.b < 0; ok &= c; print("r0 =", r0.b, " p(r0)<=", p.b, "VERIFIED" if c else "FAIL")
c = r0.b <= rs.a; ok &= c; print("r0 <= r_star =", rs.a, "VERIFIED" if c else "FAIL")
z = (Z0 + Z2*r0).b; c = z < 1; ok &= c; print("Z0+Z2*r0 <=", z, "VERIFIED <1" if c else "FAIL")
rq = ((one-Z0)/Z2).a
print("uniqueness radius min(r_star,(1-Z0)/Z2) =", min(rs.a, rq), "(open ball;",
      "limited by r_star)" if rs.a < rq else "limited by (1-Z0)/Z2)")
m = 2*Z2*Y/(one-Z0)**2; print("margin 2 Z2 Y/(1-Z0)^2 <=", m.b)
dO = r0/I(d["Om_weight"]); Om = I(d["Om_bar"])
OmI = iv.mpf([(Om-dO).a, (Om+dO).b]); St = I(d["St_scale"])*OmI/(2*iv.pi)
print("Om in", OmI); print("St in", St)
print("ALL CHECKS", "VERIFIED (A injectivity NOT checked)" if ok else "FAIL")
sys.exit(0 if ok else 1)
