# bwc_CONSTS.md: rigorous wake constants C_U, C_om and Oseen damping rates c_k (item bw-rigorous-wake-consts)

Units: cylinder radius 1, U_inf = 1, nu = 0.04, Re = 50 on D.
Weight (D3_EXTERIOR): W = sqrt(1+r) sqrt(1+s), s = r - x1.
Targets: C_U = sup_{x1>X} W|w| and C_om = sup_{x1>X} W^2 |grad w|, where w = U_mean - e1.
Tags: [P] proved here (calculus or classical identity), [E] estimate, [open] not proved, [V] input that must come from verified data.

## 1. Damping rates c_k: rigorous closed form and lower bound [P]

1.1. **Symbol.** For the k-th harmonic linearised about e1, the operator ikΩ + d1 - nu Δ acting on e^{λ x1 + iα x2} gives nu λ² - λ - (ikΩ + nu α²) = 0. The downstream root is λ = (1 - sqrt(1+4nu Z))/(2nu), with Z = ikΩ + nu α².
- Write sqrt(w) = p + iq. Then Re w = p² - q² and Im w = 2pq. With Im w held fixed, p increases with Re w.
- Hence -Re λ increases with α², and the slowest mode is α = 0 [P].
- With a = 4 nu k Ω, m = sqrt(1+a²) and q = sqrt((m+1)/2):
  c_k = (q-1)/(2nu) = 4 nu k² Ω² / ((m+1)(q+1))  (exact, using m-1 = a²/(m+1) and q-1 = (m-1)/(2(q+1))).

1.2. **Lower bound.** Use m <= 1 + a²/2 and q <= 1 + a²/8. The second follows from q² = 1 + (m-1)/2 <= 1 + a²/4. This gives
  **c_k >= nu k² Ω² / ((1 + a²/4)(1 + a²/16))  [P].**
c_k increases with Ω, so any verified lower end Ω_lo can be inserted [V: Ω is a Newton unknown, and its enclosure comes from the NK certificate].

| k | c_k exact (Ω = 0.38249) | lower bound (Ω = 0.38249) | lower bound (Ω_lo = 0.38) |
|---|---|---|---|
| 1 | 0.0058451 | 0.0058451 | 0.0057693 |
| 2 | 0.0232990 | 0.0232986 | 0.0229977 |
| 3 | 0.0521223 | 0.0521176 | 0.0514482 |

(The table was evaluated with mpmath at 20 digits. This is not interval arithmetic, but the formula is monotone and elementary, so outward rounding is trivial.)

1.3. **Kernel form of the rate [P].** The fundamental solution of ikΩ + d1 - nu Δ in R² is
  G_k(x) = (2π nu)^{-1} e^{x1/(2nu)} K_0(z r),  with z = sqrt(1/(4nu²) + ikΩ/nu) and Re z > 0.
- From K_0(z) = e^{-z} ∫_0^∞ e^{-zt}(t(t+2))^{-1/2} dt we get |K_0(z)| <= K_0(Re z).
- Also K_0(ξ) <= sqrt(π/(2ξ)) e^{-ξ} for ξ > 0.
- Since Re z - 1/(2nu) = c_k exactly, these give
  **|G_k(x)| <= (2π nu)^{-1} sqrt(π/(2 Re z · r)) · exp(-c_k r - s/(2nu)).**
- So c_k is a rigorous isotropic spatial decay rate for the frozen-e1 resolvent kernel. It is not just a leading-order WKB rate, and there is an additional wake factor e^{-s/(2nu)}.
- Caveat [P, restated from frb 4c]: this is the rate **about e1**. About e1 + w it is valid only where the wake shear C_om W^{-2} is small against c_k, which means x1 >~ 2C_om/c_k (1449 / 363 / 163 for k = 1/2/3 with C_om = 4.23). The rate about e1 + w is [open].

## 2. Leading-order wake constants: exact suprema [P as calculus, given the Oseen leading term]

**Model.** Mean force on the body is (F, 0). The mean lift vanishes by the symmetry of the time-averaged street. That symmetry is [E]; a nonzero mean lift L adds |L| to F below. Standard 2D Oseen far field (Babenko; Galdi Ch. XII): w = w_wake + w_pot + w_rem, with
- w_wake,1 = -F (4π nu x1)^{-1/2} exp(-x2²/(4 nu x1));
- |w_pot| <= F/(2π r) · (1 + O(r^{-1})), the potential/source part;
- w_rem is the remainder (section 3).

In the wake region s = r - x1 = x2²/(2x1) · (1 + O(x2²/x1²)) and 1 + r = x1(1 + O(1/x1)).

2.1. **C_U, wake part.** Put t = s:
  W|w_wake| = F (4π nu)^{-1/2} sqrt(1+t) e^{-t/(2nu)} · (1 + O(1/x1)).
The function h(t) = sqrt(1+t) e^{-t/(2nu)} has h' < 0 for t > 0 when nu < 1, so sup h = 1 at t = 0.
  **C_U^wake = F/sqrt(4π nu) = 1.9747 (at F = 1.4)** [P given F].

2.2. **C_U, potential part.** W F/(2πr) <= F sqrt((1+r)(1+2r))/(2πr), which tends to F sqrt2/(2π) = 0.3151 [P].

2.3. **C_om, wake part.** The dominant derivative is d2 w1 = w1 · x2/(2 nu x1). With y² = 2 x1 t:
  W²|d2 w_wake| = F (4π nu)^{-1/2} · g(t) · (1 + O(1/x1)),  g(t) = (1+t) sqrt(2t) e^{-t/(2nu)}/(2nu).
- The maximiser solves 1/(1+t) + 1/(2t) = 1/(2nu), giving t* = 0.043322 and g(t*) = 2.23366.
- **C_om^wake = 4.4107 (F = 1.4).**
- This is 4% above the accepted 4.234 = F e^{-1/2}/(nu sqrt(8π)), because that value dropped the (1+s) factor of W. The correction has to be adopted [P].
- d1 w1 and the w2 terms are smaller by a factor O(x1^{-1/2}) [P, from the explicit Gaussian].

2.4. **C_om, potential part.** W²|grad w_pot| <= (1+r)(1+2r) F/(2π r²), which tends to F/π = 0.446 [P].

2.5. **Combined leading bound (summed, not maximised, so safe).** At F = 1.4:
  C_U^0 <= 1.975 + 0.315 = **2.290**,  C_om^0 <= 4.411 + 0.446 = **4.857**.
Both scale linearly in F, so use an upper bound F_hi [V].

## 3. Explicit remainder structure [partly P, key constant open]

3.1. **The mean wake is not an Oseen or steady-NS field [P].** The time average of the periodic orbit satisfies
  d1 w - nu Δ w + ∇p = -div(w⊗w) - div⟨u'⊗u'⟩  in r > R_m,
where u' = Σ_{k≠0} u_k is the oscillating part. So the remainder has three sources:
- (a) the boundary data on r = R_m (matching radius);
- (b) the self-interaction w⊗w;
- (c) the Reynolds stress ⟨u'⊗u'⟩ = Σ_k u_k ⊗ conj(u_k).

3.2. **Representation [P, classical].**
  w = F_eff · E + B[w|_{r=R_m}] + E * div(w⊗w + ⟨u'⊗u'⟩),
where E is the Oseen tensor and F_eff is the net momentum flux through r = R_m. F_eff equals the body force exactly: the time-averaged momentum balance holds between the body and r = R_m [P].

3.3. **Closed a-priori inequality.** Let
- K_W = sup ||E * div G||_{W^{-1}} / ||G||_{W^{-2}}, the weighted Oseen convolution constant on r > R_m;
- β_m = the boundary-layer contribution bound, which decays like e^{-(r-x1)/(2nu)} plus O(R_m/r) off the matching circle;
- ρ = sup W²|⟨u'⊗u'⟩| on r > R_m.

With |w⊗w| <= C_U² W^{-2}:
  **C_U <= C_U^0 + β_m + K_W (C_U² + ρ).**
If 4 K_W (C_U^0 + β_m + K_W ρ) < 1, this gives
  C_U <= [1 - sqrt(1 - 4K_W(C_U^0+β_m+K_W ρ))]/(2K_W) = (C_U^0 + β_m + K_W ρ)(1 + O(K_W C_U^0)) [P as algebra].
C_om follows the same way with grad E (the constant K'_W).

3.4. **Status of the constants:**
- K_W, K'_W: [open]. No explicit value exists in the literature. Galdi XII.8 and Babenko give existence with unspecified constants. A computable bound is possible via 1.3 (k = 0: G_0 ~ (4π nu ... )^{-1/2} e^{-s/(2nu)}) together with a Young-type weighted convolution estimate. That derivation is not done here.
- Size [E]: in the wake the local nonlinearity ratio is |w|/1 = C_U/sqrt(x1) = 0.198 at X = 100 and 0.062 at X = 1000. The classical second-order laminar-wake correction is relatively O(F/sqrt(nu x1) · log x1)/(4π) [E]. So expect C_U(X) = C_U^0 (1 + O(0.2)) at X = 100 and (1 + O(0.06)) at X = 1000.
- ρ: [open → V]. It is quadratic in the harmonics, and by 1.3 about e1 it is <= Σ_k A_k² e^{-2c_k r}. It is not small for r < 1/(2c_1) ≈ 86, and it is valid only in the regime x1 > 2C_om/c_1. For X ~ 10² this is the dominant uncertainty and ties back to the open rate about e1 + w.

## 4. Inputs that must come from verified data [V]

1. **F_hi**: an upper bound on the mean drag (and |mean lift|). It comes from the verified orbit as a surface integral, or better, as the momentum flux through r = R_m. The flux is less sensitive to wall-stress error.
2. **Ω_lo**: a lower bound on the frequency, for c_k (section 1.2).
3. **R_m, the matching radius**, and sup over r = R_m of |w| and |grad w|. These feed β_m. R_m must lie inside the verified domain (currently R ~ 100 for the FD box).
4. **Harmonic amplitudes A_k on r = R_m**, for ρ.
5. **K_W, K'_W**: mathematical constants [open], not data.

## 5. Summary

| quantity | value | status |
|---|---|---|
| c_k exact formula, monotone in Ω and α² | c_1, c_2, c_3 = 0.0058451, 0.023299, 0.052122 | [P] |
| c_k >= nu k²Ω²/((1+a²/4)(1+a²/16)) | at Ω_lo = 0.38: 0.0057693, 0.022998, 0.051448 | [P] given Ω_lo [V] |
| frozen-e1 kernel decay e^{-c_k r - s/(2nu)} | | [P] |
| C_U^wake = F/sqrt(4π nu) | 1.975 (F = 1.4) | [P] leading order |
| C_om^wake = F g(t*)/sqrt(4π nu), g* = 2.2337 | 4.411 (corrects 4.234) | [P] leading order |
| potential parts | +0.315 (U), +0.446 (om) | [P] leading order |
| C_U^0, C_om^0 | 2.290, 4.857 | [P] given F_hi; F = 1.4 is [E] |
| nonlinear/Reynolds remainder, via quadratic inequality 3.3 | O(20%) at X = 100, O(6%) at X = 1000 | algebra [P]; K_W, ρ [open]; size [E] |
| rate about e1 + w | | [open] |

No MORNING_RUNS entry proposed. The one cheap computation (F_hi from the momentum flux of the existing orbit) would not close a gap while K_W is open, and the old orbit is not verified.
