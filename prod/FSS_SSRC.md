# FSS_SSRC: a rigorous enclosure of the drag Oseenlet column s_src, and a proof of Hypothesis H (fss_, Sept 25)

Method: mathematics only. The only computation was a few-second check that the scipy value lies inside the proved bracket.
**No MORNING_RUNS entry is proposed.** The enclosure below is closed form, so no computation is needed to close the gap.

## 0. Object
omann.border(): s_m = (i m/(2πν)) · J_m, where J_m := ∫_1^∞ u^{−m} K_1(zu) I_m(zu) du, for m = |k| ≥ 1 and 0 < |k| ≤ Nt/2.
The code value is V_m = quad_[1,200] + T̃_m, where T̃_m := (1/(2z))·200^{−m}/m. We take z = λR = 2500 (ν = 0.04, R = 200).
The whole analysis rests on two pointwise bounds for x ≥ z.

## 1. Pointwise bounds on K_1 I_m (proved)
(U1) K_1(x) ≤ √(π/(2x)) e^{−x} (1 + 3/(8x)). DLMF 10.40.10/10.40(ii): for real x > 0 and real ν, the Hankel remainder of K_ν
     after ℓ terms has the sign of, and is bounded by, the first neglected term when ℓ ≥ ν − 1/2. Here ν = 1 and ℓ = 2.
     The first neglected term is −15/(128x²) < 0, so the two-term sum is an upper bound.
(L1) K_1(x) ≥ √(π/(2x)) e^{−x}. √x eˣ K_1(x) is nonincreasing (DLMF 10.32.8, as in Lemma P (d)) and tends to √(π/2).
(U2) I_m(x) ≤ I_{1/2}(x) = √(2/(πx)) sinh x ≤ eˣ/√(2πx) for m ≥ 1. I_ν(x) is decreasing in ν ≥ 0 for x > 0 (standard;
     e.g. Cochran 1967 or Baricz). *This is the one cited fact that is not re-derived here.*
(L2) I_m(x) ≥ eˣ/√(2πx) · (1 − π³m²/(16x)). Proof: for integer m, I_0 − I_m = (1/π)∫_0^π e^{x cosθ}(1 − cos mθ)dθ.
     Use 1 − cos mθ ≤ m²θ²/2, and Jordan's inequality e^{x cosθ} ≤ eˣ e^{−2xθ²/π²} (the same step as Lemma P (c)). Then
     I_0 − I_m ≤ (m²/(2π)) eˣ ∫_0^∞ θ² e^{−2xθ²/π²} dθ = m² π^{5/2} eˣ/(16√2 x^{3/2}).
     Also I_0 ≥ eˣ/√(2πx), because e^{−x}√x I_0(x) decreases to 1/√(2π) (the ν < 1/2 case of the same monotonicity; alternatively
     Laplace's method with a positive remainder). Dividing gives (L2).
Combining these, for x ≥ z:

  **(1/(2x))(1 − π³m²/(16x)) ≤ K_1(x) I_m(x) ≤ (1/(2x))(1 + 3/(8x)).**

## 2. Closed-form per-mode enclosure (proved)
Put x = zu, multiply by u^{−m} and integrate over [1, ∞) using ∫u^{−m−1} = 1/m and ∫u^{−m−2} = 1/(m+1):

  **J_m ∈ [ L_m, U_m ],  L_m = (1/(2z))(1/m − π³m²/(16z(m+1))),  U_m = (1/(2z))(1/m + 3/(8z(m+1))).**

Then s_m = (i m/(2πν)) J_m, with |s_m| ≤ m U_m/(2πν) ≤ (1 + 3/(8z))/(4πνz) = 7.959e-4 · 1.00015, uniformly in m.
The relative width is (U_m − L_m)/J_m ≈ (π³m³/16 + 3m/8)/(z(m+1)):
m = 1: 4.6e-4; 2: 2.2e-3; 5: 1.6e-2; 10: 7.2e-2; 16: 0.20; 24: 0.48 (Nt = 48); 40: the lower bound is vacuous.
Check (a few seconds, scipy): V_m lies inside [L_m, U_m] for m = 1, 2, 5, 10, 16, 24, 40.
Midpoint representation: s_m = (i m/(2πν))·(L_m + U_m)/2 ± (i m/(2πν))(U_m − L_m)/2.
This is a fully rigorous replacement for the floating quad, with no quadrature and no special-function evaluation.

## 3. Error of the code's tail (proved)
Let T_m := ∫_200^∞ u^{−m} K_1 I_m du. On u ≥ 200 we have x ≥ 200z = 5e5, so §1 gives
T_m ∈ T̃_m·[1 − π³m²/(16·200z), 1 + 3/(8·200z)], and hence

  **|T_m − T̃_m| ≤ T̃_m · max(3.88e-6 m², 7.5e-7) = 7.75e-10 · m · 200^{−m}**   (z = 2500).

In s units: |Δs_m^{tail}| ≤ (m/(2πν))·7.75e-10·m·200^{−m} ≤ 1.5e-11 (m = 1) and ≤ 1.6e-14 (m = 2). The tail is negligible.
The approximation (1/(2z))200^{−m}/m is the leading term of a two-sided enclosure, not a heuristic.

## 4. "Truncation" and the quad (verified vs estimated)
- The θ-profile s_src = Re(E s) uses exactly the grid modes |k| ≤ Nt/2, so the column has no Fourier-truncation error: the row
  is posed modewise, and the discrete Λ is exact for m ≤ Nt/2. Any modes above Nt/2 belong to the ψ-row truncation defect ε_ψ
  (FFP_EPSPSI), not to s_src. |s_m| does NOT decay (it is flat to about m ~ √z = 50), so s_src is not a small function.
  It is enclosed per mode, as above.
- Nyquist remark (observation, not an error bound): at even Nt, k = −Nt/2 enters with factor i·k, and taking Re(·) keeps only
  the cos/sin part that E carries. This matches the code's intent. Whether the Nyquist column should be symmetrized is a
  modelling choice outside this item.
- The quad on [1, 200] is ESTIMATED (rel 1e-11/1e-9, not verified). For a rigorous certificate, replace V_m by the §2 midpoint
  and radius. The verified column radius is ρ_m = (m/(2πν))(U_m − L_m)/2 ≈ 3.98·m·(U_m − L_m)/2:
  m=1: 1.8e-7; m=2: 4.3e-7; m=5: 1.3e-6; m=10: 2.8e-6; m=16: 4.2e-6; m=24: 7.2e-6.
  Relative to |s_m| ≈ 7.96e-4 these are 2.3e-4 … 0.24. For a sharper high-m enclosure, split [1, ∞) into [1, u*] and [u*, ∞)
  and use (L2) only where π³m²/(16zu) is small. Alternatively, use the sharper constant 1/2 in place of π³/16 via
  1 − cos mθ ≤ m²θ²/2 together with the exact Gaussian moment and the bound cosθ ≤ 1 − θ²/2 + θ⁴/24 in place of Jordan.
  That improvement is pure mathematics and is left open. Whether ρ_m at m ≳ 16 is small enough depends on the NK budget.
  It enters as ρ·R·|D| in the ψ outer row and has to be compared against the η budget; that comparison was NOT done here.

## 5. Hypothesis H (proved, replacing the hypothesis in FFP_EPSPSI §0)
Claim. Let m ≥ 1, and let ω_m be the m-th sine coefficient of an exterior multipole vorticity (Lemma P (e):
|ω_m(s)| ≤ C s^{−2} on s ≥ R). Among the solutions of ψ_m″ + ψ_m′/r − m²ψ_m/r² = −ω_m on (R, ∞), exactly one has a
velocity perturbation that stays bounded at infinity, and that solution satisfies ψ_m, rψ_m′ = O(1) = o(r^m). This is H.
Proof. Variation of parameters with the homogeneous solutions r^{±m} (Wronskian 2m/r) gives the particular solution
  ψ_m^p(r) = (1/(2m))[ r^{−m}∫_R^r s^{m+1}ω_m ds + r^m ∫_r^∞ s^{1−m}ω_m ds ].
Both integrals converge, because |s^{1−m}ω_m| ≤ C s^{−1−m}. They give |ψ_m^p| ≤ (C/(2m))(1/m + 1/m) = C/m², and
rψ_m^p′ = (1/2)[−r^{−m}∫_R^r s^{m+1}ω_m + r^m∫_r^∞ s^{1−m}ω_m], so |rψ_m^p′| ≤ C/m. The general solution is
ψ_m^p + a r^m + b r^{−m}. The velocity from a r^m sin mθ has size |a| m r^{m−1}. For m ≥ 2 it is unbounded unless a = 0.
For m = 1 it is a uniform flow a·e_1-type term, which the far-field normalization excludes: the free stream is carried
separately by the R(I+Λ)sinθ term, and the Oseenlets by the D-column. So a = 0, and ψ_m = ψ_m^p + b r^{−m} = O(1) = o(r^m).
In particular r^{−m}g_m(r) → 0, which is exactly the step Lemma E / §1 of FFP_EPSPSI uses. ∎
Constant: with C = A_n m n C_ψ √R λ^{−3/2} (Lemma P (e)), we get |ψ_m| ≤ A_n n C_ψ √R λ^{−3/2}/m.

## 6. Status
- VERIFIED (proof): the pointwise bounds (U1), (L1) and (L2); (U2), which cites the monotonicity of I_ν in ν; the closed-form
  enclosure [L_m, U_m]; the tail error ≤ 7.75e-10·m·200^{−m}; and Hypothesis H.
- CHECKED numerically (a few seconds): the scipy V_m lie inside the bracket.
- ESTIMATED: the scipy quad values themselves. They are not needed if the §2 midpoint and radius are used.
- OPEN: a sharper lower bound at m ≳ 10, and propagating ρ_m into the NK η budget (the budget comparison was not done).
- Computation: none proposed. Nothing here needs one.
