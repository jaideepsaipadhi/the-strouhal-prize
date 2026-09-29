# a1t_ALPHA — is alpha_1 = ||grad A^-1||_{L2->L2} ~ 1 achievable? (item alpha1-theory, math only)

Units: cylinder radius 1, U_inf=(1,0), nu=0.04 (Re_D=50), Omega=0.38249 (angular frequency). A = time-periodic linearization restricted to the harmonics k<=K0, with A_k = i k Omega + (U.grad) + (.grad U) - nu Lap + couplings through u1.

## 1. Continuous per-k symbol (free stream, decoupled): proved
Far from the body, A_k tends to the constant-coefficient Oseen operator with symbol
a_k(xi) = i(k Omega + U.xi) + nu|xi|^2. Here grad A_k^-1 has symbol xi/a_k(xi), and
  g_k := sup_xi |xi|/|a_k(xi)| = sup_s s / sqrt( (kOmega - s)_+^2 + nu^2 s^4 ),
which is attained near the **resonance** U.xi = -kOmega, |xi| = kOmega:
  g_k = (1+o(1)) / (nu k Omega) = 65.4/k.
Evaluated (seconds, exact formula): k=1: 65.37; 2: 32.70; 3: 21.81; 5: 13.11; 10: 6.61; 35: 2.05; 40: 1.83.
For k=0: s/|a_0| with xi perpendicular to U equals 1/(nu s), which tends to infinity as s -> 0, so g_0 = infinity (the steady Oseen operator on the plane has no L2->L2 bounded grad-inverse).
The continuous resolvent in this norm therefore **decays like 1/k**. It does not grow.

## 2. Lower bound any certificate must respect: proved modulo a standard Weyl-sequence argument
Take the wave packets v_n = phi((x-x_n)/L_n) e^{i xi.x}, with |x_n| -> infinity upstream or laterally (where U - U_inf, grad U and u1 decay; they decay exponentially upstream) and L_n -> infinity. Then ||A_k v_n - a_k(xi) v_n|| / ||v_n|| -> 0 and ||grad v_n||/||v_n|| -> |xi|. Harmonic coupling terms act only through u1, which vanishes along the sequence, so the coupled block behaves like a diagonal one on it. Hence, **for the coupled low block in any L2-type norm that is equivalent to L2 at infinity**:
  alpha_1 >= max_{k in block} g_k.
- If the block contains k=0: alpha_1 = infinity on the exterior domain. On a truncated disc of radius R, the lowest admissible |xi| is about pi/R, so alpha_1 >~ R/(pi nu) ≈ 800 at R=100.
- If k=0 is excluded but k=1 is in: alpha_1 >= 65.4.
- The requirement alpha_1 <= 0.46–1.3 (cb_BETA, K0=40) is therefore **impossible** in this norm. The best case, alpha_1 >= g_{40} = 1.8, already needs a block made only of k ≈ 40 harmonics.

## 3. The FD numbers 18 -> 100 that grow with k
Section 1 shows the continuous quantity decays. So the growth with k **cannot be a property of the continuous operator in the L2 grad norm**. It must come from the norm or the discretization. The likely causes are all consistent with growth in k:
(i) the measurement was L2->L2 of A^-1 or of a different discrete norm, not ||grad A^-1||;
(ii) the vector 2-norm on a stretched log-polar grid is not the cell-area-weighted L2 norm. The distortion can reach sqrt(max/min cell area), which is large at R=100;
(iii) the numbers were taken at Re_c rather than 50.
I cannot say which of these is responsible without the measurement code; that part is [ESTIMATED]. Either way, the FD numbers are neither an upper nor a lower bound for alpha_1, and they should not enter any certificate.
The FD k=1..3 values (18–22) sit **below** the rigorous lower bound 65.4/k at k=1 (65). That by itself shows the FD metric is not the continuous alpha_1.

## 4. Verdict on the Schur route
The factorization kappa <= (1.25 u1)^2 alpha_1 delta1 is **unrecoverable**: it pairs sup|u1| with a global alpha_1, and the far-field resonant packets that force alpha_1 >= 65/k (or infinity at k=0) are exactly where u1 is zero.
Abandon Schur **in this factorized form**. Two alternatives keep the structure:
(A) **Weighted coupling norm.** Bound ||C A^-1|| = ||(u1.grad) A^-1|| directly, i.e. the weighted quantity ||m grad A^-1|| with the multiplier m = |u1|. The Weyl lower bound becomes sup_{far} |u1| g_k, which tends to 0, so section 2 imposes no obstruction on it. The weighted quantity is controlled by the near/wake field only. A heuristic local estimate (|u1| ≈ 0.3 near the body, resonant scale |U_loc|/(kOmega) comparable to the u1 support) gives about 20/k at k=1 [ESTIMATED, not proved]. It is plausibly O(1) only for k >~ 10–20, so the k=0,±1,±2 core must be handled differently.
(B) **No smoothing split for the core.** Treat the low bordered block (k<=2..5, including k=0 with the phase border) as one directly-inverted block in the Y/X weighted pair (ASM_WNORM / weight-consistency Lemma B). In that pair ||B||_{XxX->Y} <= 1 already needs no alpha_1. Use the high-k numerical-range bound (blockrec: kOmega c_k -> 1) for the tail. In this case kappa needs ||C_{low->high}|| ||D^-1||, which decays like 1/(kOmega) and does not involve alpha_1.
Recommended: (B), with (A) as the tool for the intermediate range of k.

## 5. Status
- PROVED: the formula for g_k, and g_0 = infinity (elementary).
- PROVED modulo writing out the standard Weyl-sequence details: alpha_1 >= max_k g_k for the coupled block. The perturbation terms decay at infinity upstream.
- ESTIMATED: the cause of the FD growth, and the weighted near-field size (about 20/k).
- MORNING_RUNS: **no entry.** No tiny run closes a gap here: the obstruction is analytic. Directive acknowledged: hand over computation only when absolutely sure, with referee APPROVED.
