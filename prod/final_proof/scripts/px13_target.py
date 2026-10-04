#!/usr/bin/env python3
"""109 (px13): (A) 'tail as a Z-term' symbol test; (B) parametrix target/Z2 without theta_e, theta_l, lift.
<1 s. Float, IND.  Inputs: C_U=1.75, G=12 (78 main row), nu=2/65, Om=0.42; L_c=454 = 102's core Lip row at theta_e=1
(r101_nk.log 'Lip_S terms core=454'); ||X|| = 3.82e3 (12 Thm N flux constant, k-uniform); C_alg-exterior 4.5 (83);
A_core = 3000 (84/102 placeholder); lam_tr = C_U r1 + G r0 ~ 0.92 (91 proxy)."""
import math
CU, G, nu, Om = 1.75, 12.0, 2/65, 0.42
print("[A] tail handled only by its Stokes-diagonal inverse + transport as Z:  q(k) = sup_{lam>=Lam^2} (C_U sqrt(lam)+G)/|ik Om+nu lam|,"
      " Neumann needs q(1+lam_tr) < 1, lam_tr ~ 0.92")
def q(k, Lam):
    best = 0.0; lam = Lam**2
    while lam < 1e8:
        best = max(best, (CU*math.sqrt(lam)+G)/math.hypot(k*Om, nu*lam)); lam *= 1.02
    return best
for Lam in (6.025, 8.24, 30.0):
    row = " ".join(f"k={k}:{q(k, Lam):.2f}" for k in (0, 25, 100, 200, 290, 400))
    kk = next((k for k in range(0, 5000) if q(k, Lam)*1.92 < 1), None)
    print(f"   Lam_T={Lam:6.3f}: {row} | first k with q(1+0.92)<1: {kk}")
print("   Lam_T needed at k=0 for q(1.92)<1:", next(L for L in range(1, 100000) if q(0, L)*1.92 < 1))

print("\n[B] target F* = (1-Z0-Z1)^2 / (2 L ||A||^2),  L = max(L_c, L_ext, L_O),  ||A|| = max(||C||, theta_X ||X|| / theta)")
Lc, Xn = 454.0, 3.82e3
for Cn, lab in ((3000, "A_core placeholder"), (3000*2.21, "x 1/sin (T* doc80 angle)"), (1e4, "pessimistic")):
    th_min = 4.5*Xn**2/(Lc*Cn**2)
    for Z in (0.35, 0.5, 0.7):
        F = (1-Z)**2/(2*Lc*Cn**2)
        print(f"   ||C||={Cn:7.0f} ({lab}); Z={Z}: F*={F:.2e}  (A2 variant, x(1+||E||)^-2 at ||E||=1: {F/4:.2e});"
              f" exterior not binding iff theta >= {th_min:.3g}")
    print(f"      ||C|| allowed for F*=1e-12 at Z=0.5: {math.sqrt(0.25/(2*Lc*1e-12)):.3g}")
# overlap cross-product row: L_O ~ M_chi^2 * c_Ag / theta_X, theta_X = theta ||C|| / ||X||
Mchi = 1 + 2*math.pi
for th in (0.02, 0.1, 1.0):
    thX = th*3000/Xn
    print(f"   L_O ~ M_chi^2 c_Ag/theta_X = {Mchi**2:.1f} c_Ag/{thX:.3g} = {Mchi**2/thX:.3g} c_Ag at theta={th} (vs L_c=454): binding iff c_Ag > {454*thX/Mchi**2:.3g}")
print("\n   102 comparison: F*=2.2e-15 = (1-0.552)^2/(2*5.54e4*(2.86e4)^2 /... ) ; removed factors: theta_e^-2 = %.0f, (theta_l C_hmK/A_core)^2 = %.0f"
      % (1/0.0916**2, (2.86e4/3000)**2))
