"""REGRESSION: THE CORRECTION MUST BE INVISIBLE AT lam_e = 0, AND VISIBLE OTHERWISE.

The derivation says t = lam/mu = 1 exactly when lam_e = 0, so at lam_e = 0 the new symbol EQUALS the
old UNCAPPED one and the 1/(1-q2) factor is a pure ROW SCALING -- the solution set is identical. Two
consequences that are checkable and that would expose an implementation slip immediately:
  (A) the steady drag must be UNCHANGED to near machine precision (it is a different equation only
      through the tanh cap, which the old code applied and the new one does not -- so any difference
      that shows up is the CAP'S error on the steady problem, which is a bound worth having, not a bug);
  (B) at lam_e != 0 the symbol must MOVE, and by the predicted amount: the omitted term is
      -(z/2)(1-t^2), and at th=0 the old symbol is ~0 while the new one should be ~ -0.68 - 13.9i
      at Re=20-ish parameters. That number was derived before the code was touched.
"""
import numpy as np, steadyom, omann

print("(A) STEADY BENCHMARK, fix=False (old, capped) vs fix=True (derived + rescaled)")
print("      Re   grid          C_D old       C_D new       |diff|      lit")
for Re, lit in ((20.0, 2.05), (40.0, 1.55)):
    for (Nr, Nt, Rn) in ((48, 40, 32.0), (64, 48, 48.0)):
        _, _, _, Do, ho = steadyom.solve(Nr, Nt, Rn, Re, verbose=False, amap=0.75, fix=False)
        _, _, _, Dn, hn = steadyom.solve(Nr, Nt, Rn, Re, verbose=False, amap=0.75, fix=True)
        print("   %5.1f   %3dx%3d R%4.1f  %10.6f   %10.6f   %.2e    %.2f  (res %.0e/%.0e)"
              % (Re, Nr, Nt, Rn, Do, Dn, abs(Do-Dn), lit, ho[-1], hn[-1]), flush=True)

print("\n(B) THE SYMBOL AT lam_e != 0 -- the predicted move (th = 0, the WAKE, where chi was 1)")
nu = 2.0/20.0
for lam_e in (0.0, 0.02+0.29j, 0.0+0.46j):
    ao = omann.Ann(24, 40, 48.0, nu, lam_e, a=0.75, fix=False)
    an = omann.Ann(24, 40, 48.0, nu, lam_e, a=0.75, fix=True)
    t = an.t
    print("   lam_e = %+.3f%+.3fj   t = %.6f%+.6fj   |t-1| = %.4f" % (lam_e.real if hasattr(lam_e,'real') else lam_e,
          lam_e.imag if hasattr(lam_e,'imag') else 0.0, t.real, t.imag, abs(t-1)), flush=True)
    print("        q2(th=0):  old %+.4f%+.4fj    new %+.4f%+.4fj    omitted -(z/2)(1-t^2) = %+.4f%+.4fj"
          % (ao.q2[0].real, ao.q2[0].imag, an.q2[0].real, an.q2[0].imag,
             (-(an.z/2)*(1-t*t)).real, (-(an.z/2)*(1-t*t)).imag), flush=True)
print("\n   (the (1-t^2) column IS the whole discrepancy at th=0, since (1-t cos0)^2 = (1-t)^2 is tiny)")
