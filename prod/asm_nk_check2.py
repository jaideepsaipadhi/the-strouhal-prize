"""asm_nk_check2.py - NK / radii-polynomial check v2 (mpmath iv, outward rounding).
Changes vs asm_nk_check.py (which is left untouched):
 (1) optional "AF_bound": a direct bound Y >= ||A F(xbar)||. If given, Y = min(AF_bound, ||A||*||F||).
 (2) the 'binding' printout is replaced by log-sensitivities of margin m = 2 Z2 Y/(1-Z0)^2:
     product bound Y=||A|| ||F||: dlog m/dlog(||A||, Lip, ||F||, 1-Z0) = (2, 1, 1, -2);
     direct Y: (||A||: 1, Lip: 1, AF_bound: 1, 1-Z0: -2).
 (3) r_max_request = radius on which the CENTRED Lip bound ||DF(x)-DF(xbar)|| <= Lip||x-xbar||
     is valid (ASM_NKLEMMA H4). Checks r0 <= r_max, Z0 + Z2 r0 < 1, and prints the
     uniqueness radius min(r_max, (1-Z0)/Z2) (strict upper bound, open).
Lemma NK-R (ASM_NKLEMMA) also needs A injective: NOT checked here (an input hypothesis).
Usage: python3 asm_nk_check2.py inputs.json   (exit 0 iff all checks VERIFIED)"""
import json, sys
from mpmath import iv, mpf
iv.dps = 40
def I(s): return iv.mpf(str(s))
d = json.load(open(sys.argv[1]))
A, L, Z0 = I(d["A_norm"]), I(d["Lip_DF"]), I(d["Z0"])
one = iv.mpf(1); ok = True
Yp = A*I(d["residual_F"]) if "residual_F" in d else None
Yd = I(d["AF_bound"]) if "AF_bound" in d else None
if Yp is None and Yd is None: sys.exit("FAIL: need residual_F or AF_bound")
direct = Yd is not None and (Yp is None or Yd.b <= Yp.b)
Y = Yd if direct else Yp
Z2 = A*L
print("Y source:", "direct AF_bound" if direct else "||A||*||F||", " Y =", Y.b, " Z2 =", Z2.b)
if not (one-Z0).a > 0: sys.exit("FAIL: Z0 >= 1")
disc = (one-Z0)**2 - 2*Z2*Y
print("1-Z0 >=", (one-Z0).a, " disc lower =", disc.a)
if not disc.a > 0: sys.exit("FAIL: discriminant not positive -> NK does not close")
rmin = (one-Z0 - iv.sqrt(disc))/Z2
r0 = I(str(mpf(rmin.b)*(1+mpf('1e-6'))))
p = Y - (one-Z0)*r0 + Z2/2*r0**2
print("r0 =", r0.b, " p(r0) upper =", p.b, "VERIFIED" if p.b < 0 else "FAIL"); ok &= p.b < 0
c1 = (Z0 + Z2*r0).b
print("Z0+Z2 r0 upper =", c1, "VERIFIED <1" if c1 < 1 else "FAIL"); ok &= c1 < 1
rq = (one-Z0)/Z2
if "r_max_request" in d:
    rm = I(d["r_max_request"])
    v = r0.b <= rm.a
    print("Lip validity radius r_max =", rm.a, ": r0 <= r_max", "VERIFIED" if v else "FAIL"); ok &= v
    rstar = min(rm.a, rq.a)
    print("uniqueness: open ball radius min(r_max,(1-Z0)/Z2) =", rstar,
          "(limited by r_max)" if rm.a < rq.a else "(limited by (1-Z0)/Z2)")
else:
    print("FAIL: r_max_request missing -> Lip validity radius unchecked (H4)"); ok = False
m = 2*Z2*Y/(one-Z0)**2
print("margin m = 2 Z2 Y/(1-Z0)^2 upper =", m.b, "(<1 needed); log10 headroom =",
      round(float((-iv.log(m)/iv.log(10)).a),3) if m.b < 1 else "none")
if direct: print("log-sensitivities dlog m: A_norm:1  Lip:1  AF_bound:1  (1-Z0):-2")
else:      print("log-sensitivities dlog m: A_norm:2  Lip:1  residual_F:1  (1-Z0):-2")
w = I(d.get("Om_weight","1")); Om = I(d["Om_bar"]); dO = r0/w
OmI = iv.mpf([(Om-dO).a, (Om+dO).b])
St = I(d.get("St_scale","1"))*OmI/(2*iv.pi)
print("Om in", OmI); print("St in", St, " (St_scale must be 2 for D=2 convention, ASM_NORM)")
print("ALL CHECKS", "VERIFIED (A injectivity NOT checked)" if ok else "FAIL")
sys.exit(0 if ok else 1)
