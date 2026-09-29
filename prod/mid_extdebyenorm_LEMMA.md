# mid-ext-debye-norm (prefix mid_extdebyenorm_): from the per-row l^inf_m Debye remainder to the ASM block norm

Pure math. The only evaluation was a <1 s arithmetic check of the constants below (inline, floating point). No MORNING_RUNS entry.
Inputs: mid_extdebye2_D2.md (Arb, VERIFIED): |rho3^{(j)}(m)| <= rhohat := 1.5949e-5 for |m|<=24, |j|<=5 (j<0 by conjugation: beta_{-j}=conj beta_j).
MID_EXTERIOR §3 (Lemma 3.1, Λ*_m). ASM_THEOREM §2.2, §8.3 and §9.1 (Wiener weight ρ^{|k|}; Y has no (1+|k|); border rows measured by |·|).
Setting: ν=0.04, R=25, z=R/2ν=312.5, ζ_k=β_kR. The exterior field is ω_k = e^{x₁/2ν} Σ_m a_m^{(k)} K_m(β_k r) e^{imθ}.

## 1. Coordinates (F1)
Define the downstream-normalised exterior coefficients
  α_{k,m} := e^{z} K_m(ζ_k) a_m^{(k)},  |m| <= 24,
so that ω_k(R,θ) = e^{z(cosθ−1)} Σ_m α_{k,m} e^{imθ}, and ∂_rω_k(R,θ) = e^{z(cosθ−1)} Σ_m (cosθ/2ν + μ_m^{(k)}) α_{k,m} e^{imθ}.
(This is exact: ∂_r e^{x₁/2ν} = (cosθ/2ν)e^{x₁/2ν}, and ∂_rφ_m = μ_m φ_m.)

## 2. Lemma N1 (conjugation factor has norm 1) — PROVED
Let E_z(θ) := e^{z(cosθ−1)}. Its Fourier coefficients are e^{−z}I_n(z) >= 0, and they sum to e^{−z}e^{z} = 1. So as a multiplier:
- on A(S¹) (Fourier-ℓ¹, Wiener): ‖E_z‖ = 1 exactly;
- on sup_θ: ‖E_z‖_∞ = 1;
- on L²(S¹): ‖E_z‖ <= 1.
With an angular weight ρ_θ^{|n|} on the rows the norm is e^{z(ρ_θ+1/ρ_θ−2)/2}: 1.016 for ρ_θ=1.01, 1.45 for ρ_θ=1.05, and 4.14 for ρ_θ=1.1. **So the rows must use ρ_θ = 1 (or ρ_θ ≤ 1.01).**
Contrast: the physical-trace route uses e^{z cosθ} and e^{−z cosθ} separately and costs e^{2z}. That is the negative result of MID_EXT_DEBYE §2.

## 3. The remainder operator
Suppose the derivative-matching row uses poly^{(k)}(m) in place of μ_m^{(k)}. The exact minus implemented row is then
  (Δx)_k(θ) = E_z(θ) Σ_{|m|<=24} ρ3^{(k)}(m) α_{k,m} e^{imθ},
which is diagonal in k and zero on every other X-component. The value row and the cosθ/2ν part are exact.

## 4. Theorem N2 (block norm) — PROVED given D2
Take the Y border-row norm ‖g‖ = Σ_{|k|<=5} ρ^{|k|} v_k ‖g_k‖_{A(S¹)}, with ρ_θ = 1. The same bounds hold with sup_θ in place of A(S¹); note that the projection onto the kept angular modes has norm 1 in A and in L², but not in sup.
(a) If X carries ‖α‖ = Σ_k ρ^{|k|} w_k Σ_m |α_{k,m}| (ℓ¹_m), then ‖Δ‖_{X→Y} <= rhohat · max_k v_k/w_k = **1.5949e-5** (for v_k = w_k).
(b) If X carries ℓ²_m and Y uses L²(S¹) with Parseval, then ‖Δ‖ <= rhohat (same number). With A(S¹) rows and ℓ²_m unknowns there is a factor √49: 1.12e-4.
(c) If X carries ℓ^∞_m (sup over m, per k), then ‖Δ‖ <= Σ_{|m|<=24}|ρ3| <= 49·rhohat = 7.8e-4. This is the conversion of the per-row ℓ^∞_m figure into an operator norm. It costs a factor 49. **Do not use ℓ^∞_m on α.**
(d) Weights on raw a_m^{(k)} (the S_j norm of MID_EXTERIOR, ‖a‖ = Σ_k ρ^{|k|} Σ_m Λ*_m |a_m^{(k)}|). By Lemma 3.1, |K_m(ζ)| <= K_m(Re ζ) = Λ_m(X_R) e^{−X_R}/√X_R, with X_R = b_kR. So |α_{k,m}| <= Λ*_m |a_m^{(k)}| e^{−c_kR}/√(b_kR), and hence
  ‖Δ‖_{a→Y} <= rhohat · max_k e^{−c_kR}/√(b_kR) <= rhohat/√(12.5·25) = **9.0e-7** (using b_k >= 1/2ν).
Proof: Wiener (Lemma N1) gives ‖E_z f‖_A <= ‖f‖_A = Σ_m |ρ3 α_m| <= rhohat Σ_m |α_m|. The k-sum is diagonal, so the ρ^{|k|} weights cancel. (b) is Parseval, (c) is Hölder, and (d) is the substitution above. ∎

Consequences, using the INDICATIVE ‖A‖ ~ 75:
- Z₀ contribution ‖A‖‖Δ‖: 1.2e-3 in case (a), 0.059 in case (c).
- Residual contribution to ‖F(x̄)‖_Y: rhohat·‖ᾱ‖ in case (a). That is 1.6e-5·‖ᾱ‖_{ℓ¹}, which is comparable to the 4e-5 budget of §9.1 unless ‖ᾱ‖ ≲ 1. So Δ must NOT be left in the residual. Either put it into Z₀ with the polynomial rows, or use exact μ_m (see I2 below).

## 5. Interface condition for F1 (to forward team: spec_/nk_/ccert_)
I1. For each harmonic |k| <= 5, the primary unknowns are α_{k,m}, |m| <= 24, as defined in §1. They are never recovered from interior traces. Modes |m| > 24 go to the exact tail block. Harmonics |k| > 5 are NOT covered by D2 and need an extension of D2 (a sub-second Arb evaluation; no run is proposed).
I2. The matching rows are posed in physical angle at r = R:
  ω_k(R,·) = E_z·Σα e^{imθ}  and  ∂_rω_k(R,·) = E_z·Σ(cosθ/2ν + μ̃_m)α e^{imθ}.
  Here μ̃_m is either the Debye polynomial (the remainder is then Theorem N2) or, **preferably**, an Arb enclosure of μ_m itself. In the α coordinates μ_m is just a diagonal constant, so the remainder shrinks to the interval width (~1e-30) and Theorem N2 becomes a safety bound only.
I3. E_z is applied through the coefficients e^{−z}I_n(z) (the exponentially scaled Bessel function, all in [0,1]). e^{z cosθ} and e^{−z} are never formed separately.
I4. Norms: X gets Σ_k ρ^{|k|} Σ_m |α_{k,m}| (ℓ¹_m). The Y border rows use Σ_k ρ^{|k|}‖·‖_{A(S¹)} with ρ_θ = 1. The ASM seminorm d (sup W³|ω_k| on r ≤ R) is unchanged. The exterior E^ω bounds then read S_j <= Σ_m |α_m| e^{c_jR}√(b_jR)·Λ*_m/|Λ_m(ζ)|-type. Converting back through §4(d) needs a lower bound on |K_m(ζ_k)| for complex ζ. That lower bound is OPEN (not needed for Theorem N2).

## Status
| piece | status |
|---|---|
| N1 conjugation factor norm 1 (A, sup, L²); ρ_θ blow-up formula | PROVED |
| N2 (a)–(d) block norms 1.59e-5 / 1.59e-5 / 7.8e-4 / 9.0e-7 | PROVED given D2 (Arb-VERIFIED) |
| |k| > 5 | NOT covered |
| lower bound on |K_m(ζ)| for α → S_j | OPEN |
| forward adoption of I1–I4 | forward team |
No MORNING_RUNS entry. User direction (to all 15): hand over computation only when absolutely sure, with the referee's agreement, that the small computation closes the gap. None is needed here.
