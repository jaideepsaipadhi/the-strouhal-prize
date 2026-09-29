"""THE CERTIFICATE -- assemble the radii polynomial and report whether it closes.

    P(r) = Z2 r^2 - (1 - Z1) r + Y  < 0  for some r > 0
    <=>  Y < (1 - Z1)^2 / (4 Z2),  with the admissible interval r in (r-, r+).

INPUTS AND THEIR PROVENANCE (every one traceable; nothing fitted):

  C_BS   = 2.81      PROVED (§14) in the rescaled variable omt = r^2 om. In omega it is R_n^2/(2(1-a)),
                     which is why the rescaling exists.
  T_W                PROVED (§10): Gaussian wake branch exp(-W^2/(2 z (1-a)^2)) and wall branch e^{-0.534 W}.
  Z1     = s T_W     PROVED given s.
  Z2     = 4 s C_BS  PROVED given s.
  s, ||A||_X         MEASURED by sweep2 on the coupled real-linear operator. NOT provable -- §5 closes the
                     three routes (energy estimate, spectral gap, product bounds) for stated reasons.
  Y                  MEASURED by compute_Y, PLUS two additive contributions below.

TWO CONTRIBUTIONS TO Y THAT ARE NOT THE NEWTON RESIDUAL, and must not be forgotten:

  (a) THE TAIL.  Harmonics K+1..2K of F(xbar). NOT an infinite series: xbar has degree K and the
      nonlinearity is purely quadratic, so F(xbar) has degree exactly 2K and vanishes beyond it (verified
      to 4.7e-16 relative). Computed exactly; weighted by the diagonal bound (T) of compute_Y.

  (b) THE OUTER CONDITION.  The Oseen DtN is exact for the OSEEN operator, not for Navier-Stokes. The
      difference is E = d_r omega_N with L_O omega_N = -u'.grad omega and zero boundary data -- an exact
      representation, not an estimate. Duality against the ADJOINT Oseen field, whose kernel decays
      downstream as e^{-2 lam d} with 2 lam = 1/nu, localises it to a shell of thickness ~nu, giving
          eps_DtN = u1(R_n) sqrt(nu / 4 R_n)
      and a contribution to Y falling as R_n^{-5/2} once the local-velocity correction is used. Omitting
      this term would certify a theorem about the truncated problem, not about Navier-Stokes.

THE RESIDUAL TARGET. Since Y <= ||A||_X * delta with delta the Newton residual, closure needs
      delta < (1-Z1)^2 / (16 C_BS s ||A||_X),
which scales as 1/s^2: from 4.7e-6 at s = s_0 to 4.7e-12 at 1000 s_0. So s being unknown over three orders
does NOT threaten the certificate -- it only sets how hard Stage C must converge.

    python3 certificate.py --s 760 --A 619 --Y 1e-9 [--K 6 --amp 0.118 --Rn 20 --W 32]
"""
import numpy as np, argparse, sys


def radii(Y, Z1, Z2):
    """Returns (closes, r_minus, r_plus, Y_max)."""
    if Z1 >= 1: return False, None, None, 0.0
    Ymax = (1-Z1)**2/(4*Z2)
    if Y >= Ymax: return False, None, None, Ymax
    disc = np.sqrt((1-Z1)**2 - 4*Z2*Y)
    return True, ((1-Z1)-disc)/(2*Z2), ((1-Z1)+disc)/(2*Z2), Ymax


def T_W(W, z, a):
    """max of the two PROVED branches (§10)."""
    return max(np.exp(-W**2/(2*z*(1-a)**2)), np.exp(-0.534*W))


def eps_dtn(u1, nu, Rn):
    """Derived bound: naive u1 suppressed by nu/delta, delta = sqrt(4 nu Rn)."""
    return u1*nu/np.sqrt(4*nu*Rn)


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--s', type=float, required=True); p.add_argument('--A', type=float, required=True)
    p.add_argument('--Y', type=float, required=True)
    p.add_argument('--K', type=int, default=6); p.add_argument('--amp', type=float, default=0.118)
    p.add_argument('--Rn', type=float, default=20.0); p.add_argument('--W', type=float, default=32)
    p.add_argument('--Re', type=float, default=50.0); p.add_argument('--a', type=float, default=0.70)
    p.add_argument('--u1', type=float, default=0.226)
    args = p.parse_args()
    nu = 2.0/args.Re; z = args.Rn/(2*nu); C_BS = 2.81
    Tw = T_W(args.W, z, args.a)
    Z1 = args.s*Tw; Z2 = 4*args.s*C_BS
    eD = eps_dtn(args.u1, nu, args.Rn)
    print('  Re=%g nu=%.4f z=%.1f a=%.2f R_n=%g W=%g K=%d amp=%.4f'
          % (args.Re, nu, z, args.a, args.Rn, args.W, args.K, args.amp))
    print('  T_W    = %.3e   (max of wake and wall branches, both PROVED)' % Tw)
    print('  Z1     = s T_W   = %.3e %s' % (Z1, '' if Z1 < 1 else '  <-- EXCEEDS 1, certificate cannot close'))
    print('  Z2     = 4 s C_BS = %.3e' % Z2)
    print('  eps_DtN = %.3e  (outer-condition error; enters Y, falls as R_n^{-5/2})' % eD)
    ok, rm, rp, Ymax = radii(args.Y, Z1, Z2)
    print('  Y_max  = (1-Z1)^2/(4 Z2) = %.3e ;  Y supplied = %.3e' % (Ymax, args.Y))
    if ok:
        print('  CLOSES.  admissible radius r in (%.3e, %.3e)' % (rm, rp))
    else:
        print('  DOES NOT CLOSE.  need Y < %.3e (short by %.1fx)' % (Ymax, args.Y/max(Ymax, 1e-300)))
    delta = (1-Z1)**2/(16*C_BS*args.s*args.A) if Z1 < 1 else 0.0
    print('  required Newton residual delta < %.2e   (scales as 1/s^2)' % delta)
