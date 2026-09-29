# ASM_WRES: W^3-weighted Y-norm of F(xbar), and the weight fix (assembly, asm-lip-weighted-residual)
Pure math; one seconds-long weight evaluation. No residual data exist for a spectral xbar (spec_orbit was REJECTED, never run), so no measured ||F||_Y is available.

## 1. Is ~2e-6 achievable with the isotropic W^3 Y-weight? (W^2=(1+r)(1+r-x1), R=100)
max_{r=R} W^3 = (101*201)^{3/2} = 2.89e6 (upstream), 1.03e6 (x1=0), 1.02e3 (wake).  [VERIFIED]
A finite Chebyshev x Fourier xbar has a residual that is a global polynomial. Its error does NOT inherit the
exp(-(r-x1)/(2nu)) = exp(-12.5(r-x1)) upstream decay of the true vorticity: it is spread at roughly uniform size.
The target ||F||_Y <= 2.2e-6 (5.6e-7 with the NIGHT_LOG ||A||=150 figure) therefore needs an unweighted upstream residual
<= 7.6e-13 (resp. 1.9e-13). That is O(10^3 eps_mach) on O(1) fields, before interval arithmetic inflation over
~N_xi*N_phi*K ~ 1e4 summed coefficients (the Sum|coeff| bound in ROUTE_B_RESIDUAL). VERDICT: not achievable robustly
in double precision [ARGUED, not proved; the precision-floor estimate is ESTIMATED]. The weight, not the orbit, is the obstacle.

## 2. Fix: capped (anisotropic upstream) weight
  What^2 = (1+r) * (1 + min(r - x1, h)),   h = 1 (recommended; any fixed h >> 2nu = 0.08 works)
- In the wake (r-x1 = x2^2/(2x1)+... = O(1)), What = W, so the parabolic wake structure is kept.
- Upstream/lateral, What^2 = (1+r)(1+h), so the extra (1+r-x1) decay is dropped. The true vorticity there is exp-small anyway.
max_{r=R} What^3 [VERIFIED, seconds]:  h=0.5: 1.86e3 | h=1: 2.87e3 | h=2: 5.3e3 | h=4: 1.13e4 | h=8: 2.74e4.
With h=1 the required unweighted residual is 2.2e-6/2.9e3 = 7.6e-10 (or 1.9e-10 with ||A||=150). That is
consistent with the ROUTE_B_RESIDUAL spectral expectation (~1e-10) and with spec_mms (1e-11..1e-12 rel). It is
ACHIEVABLE IN PRINCIPLE [ESTIMATED; it needs a real spectral xbar]. The margin with ||A||=150 is thin (~2x), so h=0.5 gains another 1.5x.
Alternative (weaker): lighter exponent only on k=0 rows (W^1 instead of W^3). This does not help, because the dominant
upstream weight also sits on the k!=0 rows and on the DtN trace rows (W(R,theta)^3). REJECTED in favour of the cap.

## 3. Lipschitz under What (recomputed)
(a) Interior bilinear: What^3|grad^perp psi_j . grad om_l| <= (What|grad psi_j|)(What^2|grad om_l|) is a POINTWISE identity
    valid for ANY positive weight. The rho-submultiplicativity and 2ab+... steps are weight-independent.
    Lip_int unchanged (<=1 in the adopted Y; 2 in the ASM_LIPSCHITZ sum-norm).  [PROVED]
(b) k=0 flux (E1 fix): What^2|om0 grad psi| <= (What|om0|)(What|grad psi|), so it is again pointwise.  [PROVED]
    CAVEAT: Lemma P (sup W|om0| <= C_om sup W^2|grad om0|) FAILS uniformly with What. Along off-wake rays
    int ds/What^2 ~ log(R)/(1+h), so C_om ~ sqrt((1+R)(1+h)) log R/(1+h) ~ 30 (h=1).  [ESTIMATED]
    Fix: keep e = sup What|om0| as an INDEPENDENT X component, not as an equivalent-norm addition. Lip<=1 still holds
    (it uses a*e directly), and ||A|| must bound the e-row, which is available in fixed-point form. Z2 = ||A|| unchanged in form.
(c) DtN rows (ASM_LIPSCHITZ §4): the Omega-second-derivative term, worst case 0.4r at row scale 2.9e6, becomes
    0.4r*2.9e3/2.9e6 = 4e-4 r (h=1).  [INDICATIVE: inherits the §4 inferred data layout]
    Lambda'_k/(1+k) <= ~1 stays scale-free if the trace rows use What(R,theta)^3.
(d) D, phase and F_D rows are linear and contribute 0 (unchanged).
Net: Lip(DF) <= 1 in the What-adopted Y, with e independent.  [PROVED modulo (b) caveat bookkeeping]

## 4. Cost of the change: what ||A|| must now absorb
The operator only transports downstream (for k!=0 it is damped at rate c1 = nu*Om^2 = 5.85e-3; upstream diffusion is e^{-12.5 d}).
The ratio What(x)/What(y) for x in the downstream cone of y is <= ((1+R)/(1+r_y))^{1/2}, the same structure as for W.
So the cap introduces no new transport loss [ARGUED]. The exterior analysis (D3_EXTERIOR, GALDI_B) must be restated with the
capped weight: upstream Oseen vorticity is exponentially small, so What^3|om| <= C holds a fortiori. Velocity: What|u| ~ r^{-1/2} is
easier than W|u| ~ O(1).  [ARGUED; needs the D3 constants rechecked, MISSING]

## 5. Remains
- A measured ||F(xbar)||_Y needs a spectral xbar (none exists). No MORNING_RUNS entry: no computation is certain to close this.
- D3/GALDI exterior restatement in What; the e-row of ||A||; the reconciliation of the h choice with the certificate weights D_X, D_Y.
