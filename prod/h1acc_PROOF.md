# h1acc: accretivity of the Oseen DtN boundary term (hypothesis H1 of blkrec_BOUND.md)

Purely mathematical. The only computation is h1acc_check.py (under 1 s of quadrature). No MORNING_RUNS entry is proposed.

## Setting
Block k, with lam = i k Om. Interior annulus 1<r<R, v=0 at r=1, div v=0.
  L v = lam v + (U.grad)v + (v.grad)U - nu Lap v + grad p.
The boundary integrals at r=R (normal e_r, ds = R dtheta) are
  B(v) := Re int_{r=R} [ -nu d_r v . conj(v) + p conj(v_r) + (1/2)(U.e_r)|v|^2 ] ds,
so Re<Lv,v> = nu||grad v||^2 + Re<(v.grad)U,v> + B(v). The imaginary lam and the skew convective part contribute nothing to the real part.

## Theorem [PROVEN]
Suppose the outer condition is the EXACT exterior Oseen DtN at frequency lam: (v,p) on r=R equals the trace of the decaying solution w
of lam w + (U_inf.grad)w - nu Lap w + grad p = 0, div w = 0 in r>R. (For Re lam = 0 and k != 0 the decay is exponential. For k=0 the
Oseen wake gives |w|^2 ~ 1/r on a sqrt(r)-wide wake, so the flux at infinity is O(r^{-1/2}) and tends to 0.) Then

  B(v) = nu ||grad w||^2_{L2(r>R)} + (1/2) int_{r=R} ((U-U_inf).e_r) |v|^2 ds.        (*)

Proof: multiply the exterior equation by conj(w) and integrate over r>R, where the outward normal is -e_r. The real parts are:
viscous nu||grad w||^2 + nu Re int d_r w.conj(w); pressure -Re int p conj(w_r); convection -(1/2) int (U_inf.e_r)|w|^2. The sum is 0.
Substituting into B, the U_inf flux cancels exactly, which is the whole point. QED.

Consequences.
 (a) If U = U_inf on r=R, then B >= 0 and H1 holds exactly, with a gain of nu||grad w||^2_ext.
 (b) With a time-dependent U(t), let d_R := sup_{t,theta} |U(R,theta,t) - U_inf|. The space-time version of (*) (used in 3b) gives the
     same bound, because the m != 0 harmonics of U enter only through the pointwise flux (1/2)((U(t)-U_inf).e_r)|v|^2. So
       B >= -(1/2) d_R ||v||^2_{L2(r=R)}.
 (c) Trace [PROVEN, elementary]. For v(1)=0, R|v(R)|^2 = int_1^R d_r(r|v|^2) dr, so
       ||v||^2_{L2(r=R)} <= ||v||^2 + 2||v|| ||grad v||.

## Correction constant for blkrec (2.1) [PROVEN]
Use 2 d_R alpha g <= ... . Young with a fraction eta in (0,1) of the viscosity gives d_R alpha g <= eta nu g^2 + d_R^2 alpha^2/(4 eta nu).
Hence, in the proof of (2.1):
    Y_0  ->  Y_0 + Delta_H1,   Delta_H1 = d_R/2 + d_R^2/(4 eta nu),   and   nu -> (1-eta) nu  in the a_0^2/(4 eps nu) term and in beta_k.
With eta = 1/2: Delta_H1 = d_R/2 + d_R^2/(2 nu). No extra condition is needed at k >= k0. The large-k asymptotics kOm c_k -> 1 are unchanged,
and only the threshold k0 moves (by roughly Delta_H1/Om).
Sign condition for exact accretivity (Delta_H1 = 0): (U - U_inf).e_r >= 0 on r=R for all t. In general this does not hold (the wake deficit
has U_x < U_inf, which makes the flux negative on the outflow side), so use the Delta_H1 correction.

## Symbolic/numeric check [VERIFIED, h1acc_check.py, < 1 s]
Exact exterior Oseen potential modes phi = r^-n e^{in theta}, w = grad phi, p = -(lam phi + d_x phi), nu=0.04, R=3, lam=0.8i.
B(w) is compared with nu||grad w||^2_ext:
  n=1: 0.0124112 vs 0.0124112;  n=2: 0.0082742 vs 0.0082742;  n=3: 0.0027581 vs 0.0027581 (relative agreement 1e-10).
This confirms (*), including the exact cancellation of the U_inf flux, on nontrivial modes. The vortical (Bessel) modes are covered by the
proof, not by the check.

## ESTIMATED / OPEN
 - Whether omann's rows ARE the exact exterior Oseen DtN for every block k. They implement a psi |m|-multiplier (Laplace exterior) plus an
   Oseen vorticity source with mu_of(lam, lam_e). (*) needs lam_e = i k Om/(appropriate scaling) per block, and exact (untruncated) theta
   modes. The discrete/truncated rows add an FD consistency error that is NOT covered here. It must be treated as a perturbation of size
   ||DtN_FD - DtN_exact|| and added to Delta_H1.
 - d_R: no rigorous value yet. From the old orbit, |U - U_inf| at R=100 should be O(D/sqrt(R)) in the wake, i.e. small, but this is not enclosed.
   For nu=0.04, the d_R^2/(2nu) term is 12.5 d_R^2, so d_R <~ 0.05 keeps Delta_H1 < 0.06 (ESTIMATED).
 - H1 is therefore reduced to: (i) rigorous sup enclosure of d_R, and (ii) the DtN discretization defect.
