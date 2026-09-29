"""asm_nk_check3.py - NK radii-polynomial checker v3 (item asm-harness-v3-z2direct). NEW file;
asm_nk_check.py, asm_nk_check2.py, asm_nkcheck2_check.py untouched. mpmath iv, outward rounding.
REQUIRED (no defaults; JSON key or --key=value): A_norm, Lip_DF, Z0, Om_bar, r_star, St_scale,
  Om_weight, Om_norm, Om_norm_inputs, and residual_F and/or AF_bound.
Om_norm in {sum,max,l2}: X-norm = ||u|| + w|Om| / max(||u||, w|Om|) / sqrt(||u||^2+w^2|Om|^2).
  Om_norm_inputs = convention under which A_norm, Lip_DF, Z0, Z2_direct, AF_bound were computed;
  MUST equal Om_norm (else FAIL: the bounds are for a different norm). In all three, ||x-xbar||<=r
  gives |Om-Om_bar| <= r/w (used for the St enclosure); for 'sum' the u-part obeys ||u-ubar||<=r-w|dOm|.
OPTIONAL direct Z2: Z2_direct = sup_{x in B(xbar,Z2_direct_radius), x!=xbar} ||A(DF(x)-DF(xbar))||/||x-xbar||,
  with Z2_direct_radius (REQUIRED if Z2_direct given). Math: NK needs only
  ||A(DF(x)-DF(xbar))|| <= Z2 ||x-xbar|| on B(r0) and on the uniqueness ball, and
  ||A(DF(x)-DF(xbar))|| <= ||A|| Lip ||x-xbar|| on B(r_star); so Z2 = min(Z2_direct, ||A|| Lip) is valid on
  B(min(r_star, Z2_direct_radius)) =: B(rho) when Z2_direct is used, B(r_star) otherwise. Checks r0 <= rho.
Y = min(AF_bound, ||A|| ||F||). p(r)=Y-(1-Z0)r+Z2 r^2/2. Checks p(r0)<0, r0<=rho, Z0+Z2 r0<1.
A injectivity NOT checked (see ASM_INJ.md). Usage: python3 asm_nk_check3.py in.json [--key=value ...]"""
import json, sys
from mpmath import iv, mpf
iv.dps = 40
def I(s): return iv.mpf(str(s))
d = json.load(open(sys.argv[1]))
for a in sys.argv[2:]:
    k, v = a.lstrip("-").split("=", 1); d[k] = v
req = ["A_norm","Lip_DF","Z0","Om_bar","r_star","St_scale","Om_weight","Om_norm","Om_norm_inputs"]
miss = [k for k in req if k not in d]
if miss: sys.exit("FAIL: missing required inputs (no defaults): %s" % miss)
conv, convin = str(d["Om_norm"]).lower(), str(d["Om_norm_inputs"]).lower()
if conv not in ("sum","max","l2"): sys.exit("FAIL: Om_norm must be sum|max|l2, got %r" % conv)
if convin != conv: sys.exit("FAIL: Om_norm=%s but inputs computed in %s norm" % (conv, convin))
print("Om-norm convention:", conv, "(inputs declared consistent) VERIFIED")
if "residual_F" not in d and "AF_bound" not in d: sys.exit("FAIL: need residual_F or AF_bound")
if "Z2_direct" in d and "Z2_direct_radius" not in d: sys.exit("FAIL: Z2_direct needs Z2_direct_radius")
A, L, Z0, rs, w = I(d["A_norm"]), I(d["Lip_DF"]), I(d["Z0"]), I(d["r_star"]), I(d["Om_weight"])
if not w.a > 0: sys.exit("FAIL: Om_weight must be > 0")
one = iv.mpf(1); ok = True
Yp = A*I(d["residual_F"]) if "residual_F" in d else None
Yd = I(d["AF_bound"]) if "AF_bound" in d else None
direct = Yd is not None and (Yp is None or Yd.b <= Yp.b)
Y = Yd if direct else Yp
Z2p = A*L; rho = rs.a; z2src = "||A||*Lip"; Z2 = Z2p
if "Z2_direct" in d:
    Z2d, rd = I(d["Z2_direct"]), I(d["Z2_direct_radius"])
    if Z2d.b < Z2p.b:   # direct bound used -> valid only on B(min(r_star, Z2_direct_radius))
        Z2, z2src, rho = Z2d, "direct sup ||A(DF(x)-DF(xbar))||/||x-xbar||", min(rs.a, rd.a)
print("Y source:", "direct AF_bound" if direct else "||A||*||F||", " Y<=", Y.b)
print("Z2 source:", z2src, " Z2<=", Z2.b, " (||A||Lip<=", Z2p.b, ")  validity radius rho =", rho)
if not (one-Z0).a > 0: sys.exit("FAIL: Z0 >= 1")
disc = (one-Z0)**2 - 2*Z2*Y
if not disc.a > 0: sys.exit("FAIL: discriminant not positive -> NK does not close")
r0 = I(str(mpf(((one-Z0-iv.sqrt(disc))/Z2).b)*(1+mpf('1e-6'))))
p = Y - (one-Z0)*r0 + Z2/2*r0**2
c = p.b < 0; ok &= c; print("r0 =", r0.b, " p(r0)<=", p.b, "VERIFIED" if c else "FAIL")
c = r0.b <= rho; ok &= c; print("r0 <= rho =", rho, "VERIFIED" if c else "FAIL")
z = (Z0 + Z2*r0).b; c = z < 1; ok &= c; print("Z0+Z2*r0 <=", z, "VERIFIED <1" if c else "FAIL")
rq = ((one-Z0)/Z2).a
print("uniqueness radius min(rho,(1-Z0)/Z2) =", min(rho, rq), "(open ball;",
      "limited by rho)" if rho < rq else "limited by (1-Z0)/Z2)")
print("margin 2 Z2 Y/(1-Z0)^2 <=", (2*Z2*Y/(one-Z0)**2).b)
dO = r0/w; Om = I(d["Om_bar"])
OmI = iv.mpf([(Om-dO).a, (Om+dO).b]); St = I(d["St_scale"])*OmI/(2*iv.pi)
print("|dOm| <= r0/w (valid for", conv, "norm); Om in", OmI); print("St in", St)
print("ALL CHECKS", "VERIFIED (A injectivity NOT checked)" if ok else "FAIL")
sys.exit(0 if ok else 1)
