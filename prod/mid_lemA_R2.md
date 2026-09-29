# mid_lemA_R2 — ASM_THEOREM §7 red flag R2 (Lemma A geometry): disposition (middle team, pure math)

## 0. Prior-closure check
No asm_ item closes R2 (ASSEMBLY_LOG only lists "the R2 constant" as MISSING, lines 411/412/825, and those refer to a different
R1/R2 option pair of asm_norm_rb). The FORWARD team already repaired the geometry: FFA_LEMMA_A.md §2 (Lemma A0), item
ff3-lemmaA, ACCEPTED_WITH_CAVEATS in NIGHT_LOG; middle zone re-checked and accepted in ff3-lemmaA-fix (NIGHT_LOG ~l.387).
So this file does not re-derive anything. It maps R2 onto that accepted result and states which numbers change.

## 1. Why Lemma A0 closes R2 (checked by hand line by line)
R2 says the ROUTE_B_MATH Step 3 bound uses dist(x, y) >= |y| - R0/2, which holds only for |x| <= R0/2, while the bound is used on r <= R0.
Lemma A0 bounds sup over ALL x in R^2 of |E * f|, for f supported in |y| > R0 with |f| <= S(1+|y|)^{-q}:
 (a) near part |x-y| < 1: the kernel singularities |z|^{-1} and |z|^{-3/2} are integrable over the unit disc, giving N_k * S(1+R0)^{-q}.
     This is exactly the region R2 flags (x within distance < 1 of a source, possible only when |x| > R0 - 1).
 (b) potential part |z|^{-1}: Hardy-Littlewood rearrangement. h*(rho) = h(sqrt(rho^2+R0^2)) because the level sets of h are annuli
     {R0 < |y| < s} of area pi(s^2 - R0^2). This gives (2pi)^{-1} int |x-y|^{-1} h <= int_0^inf (rho^2+R0^2)^{-q/2} d rho = P_q R0^{1-q},
     uniformly in x. It needs no distance assumption at all.
 (c) wake part: the three-zone split in polar coordinates about x. Zone rho <= |x|/2 uses |y| >= max(R0, |x|/2), and support
     gives |y| > R0 regardless. No R0/2 geometry enters.
The 1/|x-y| kernel is therefore handled without a log-singular estimate. The rearrangement is sharper than a log bound, because
(2pi)^{-1}|z|^{-1} is locally integrable in 2D. A log-singular estimate would only be needed on a curve; that happens for the
Lamb single layer at |y| = R0, and FFA §4 treats it with the kr <= 1 refinement |k e^{kz1}K1 - 1/r| <= 4k.
Alternative (shrink the interior domain to R0/2): REJECTED. The certificate row lives on 1 < r < R. Restricting to r <= 12.5 would
leave 12.5 < r < 25 uncovered, and it buys nothing because A0 is uniform in x.

## 2. New constants (nu = 0.04, k = 12.5; closed forms re-evaluated in double precision, seconds)
N_k = 7.263. K(2,R0), the coefficient of 2 a1 d1: 0.9067 / 0.4508 / 0.2247 / 0.1122 at R0 = 25 / 50 / 100 / 200.
K_Gamma(R0), the coefficient of a1^2 (layer): 2.683 / 1.884 / 1.318 / 0.922. All reproduce the FFA table.
Lemma A (all x): sup|u| <= 2 a1 d1 K(2,R0) + a1^2 K_Gamma(R0). Z0 coupling: K(2,R0)(a1^v d1^h + a1^h d1^v) + K_Gamma a1^v a1^h.
With the outer layer (NIGHT_LOG ff3-lemmaA caveat 1): coefficient K_Gamma(R0) + K_Gamma(R) = 4.00 at (R0, R) = (25, 100).

## 3. Accepted numbers that change
- ASM_THEOREM N5.6 "K_ext(25) ~ 2.4 (Lemma A) [DOUBT]" and ROUTE_B_MATH K_ext = 1.21/0.85/0.70: WITHDRAWN. Replace with §2.
  Note also the rate (c1 = nu Omega^2 at Re_c, which is non-conservative; ASSEMBLY_LOG l.916) no longer enters, since A0 uses X-weights and not Oseen decay.
- Prop. D form b_in/(1-eta_in) + K_ext A1^2 b_in: already superseded by ASM_K0 M1 (the A1^2 term goes to Y0, the linear term to Z0).
  The Z0 coupling is the §2 bilinear form times b_in.
- UNCHANGED: b_in, eta_in / C_C (Lemma C), the DtN constants. R2 affects only the Lemma A source-to-interior bound, not the interior/DtN operator.
- The "<~ 0.02" coupling estimate: withdrawn. There are no Re=50 values of a1, d1 yet.

## 4. Status
R2: CLOSED by the accepted FFA Lemma A0. This file is the mapping plus a hand re-check; no new theorem.
Remaining (not R2; inherited): (D-ext) sources r > R; the weighted sup W|u| and the d_r u trace; linearization about U instead of e1;
k >= 1 <- 0, 2 entries; a1, d1 numbers at Re = 50; interval re-evaluation of K and K_Gamma (trivial closed forms).
No MORNING_RUNS entry.
