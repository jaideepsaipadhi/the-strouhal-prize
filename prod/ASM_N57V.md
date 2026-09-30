# ASM_N57V — Oseen velocity kernel and W|∇ψ₀| from div(W⁻²) data, ν = 1/25   [asm_n57v_, round 1, awaiting referee]
Pure math. The only computation was asm_n57v_check.py (a few seconds), and its numbers are INDICATIVE. There is no MORNING_RUNS entry.
Notation as in ASM_N57: a = 1/(2ν) = 12.5, Φ = (2πν)⁻¹e^{az₁}K₀(a|z|), E = (2π)⁻¹log|z|, d = |z| − z₁, L = ∂₁ − νΔ.
Setting: Lω = ∇·g, −Δψ = ω, u = ∇^⊥ψ, G := sup W²|g|.

## 1. Exact velocity kernel [PROVED]
Put Ψ := E*Φ, which is defined through its second derivatives. The Fourier symbol of ∂ᵢ∂ⱼΨ is ξᵢξⱼ/(|ξ|²(iξ₁+ν|ξ|²)). Every entry of the Hessian decays, so it is unique.
- Comparing symbols gives ∂₁∇Ψ = ∇E + ν∇Φ and ΔΨ = Φ.
- Hence, exactly: Hess Ψ = M(∂₁E, ∂₂E) + ν M(∂₁Φ, ∂₂Φ) + diag(0, Φ), where M(p,q) = [[p,q],[q,−p]] and |M(p,q)|_op = √(p²+q²).
- The velocity is u = −∇^⊥∂ⱼΨ * gⱼ, so |u(x)| ≤ ∫|H(x−y)| |g(y)| dy, where H = Hess Ψ rotated.

Kernel bound, valid for all z ≠ 0:
  |H(z)| ≤ 1/(2π|z|) + 0.7278·e^{−ad/2}/|z| + 1.4105·e^{−ad}/√|z|.
- The second term is νC_Φ = 4.573/(2π), with C_Φ from ASM_N57 §1 (referee-VERIFIED).
- The third term uses K₀(ζ) ≤ √(π/2ζ)e^{−ζ} for all ζ > 0. This gives Φ ≤ (2√(πν))⁻¹|z|^{−1/2}e^{−ad}, and (2√(π/25))⁻¹ = 1.4105.
- There is no log singularity at 0: the |z|^{−1/2} bound holds at every scale.
- The 1/(2π|z|) term is the potential (circulation) part. Its size is structural: a point flux g = δe₁ produces net circulation 1 (the slice mass of Φ is 1), so ψ ≈ −E far off the wake.

## 2. NEGATIVE: sup W|∇ψ₀| ≤ C·G is FALSE [PROVED at standard-asymptotics level; the rate is INDICATIVE-checked]
The request was an explicit constant C_u with sup W|u| ≤ C_u G. No finite C_u exists. There are three independent √L failures.
- (a) Wake axis, x = (L, 0). Take g = (0, W⁻²), so that u₂ ≈ Φ*g₂.
  - The ∂₁E and ν∂₁Φ entries of H₂₂ are lower order, and the ∂₂ entries vanish by y₂-symmetry.
  - Heat-slice argument: for s = L − y₁ ∈ (0, L/2), g ≈ 1/L across the Φ-width, which gives ∫ds/L ~ const. For y₁ < L/2, the Φ slice has height ~ L^{−1/2} and the g slice has mass ~ y₁^{−1/2}, which gives ∫y₁^{−1/2}dy₁·L^{−1/2} ~ const.
  - So u₂(L, 0) → c > 0, while W(L, 0) = √(1+L). Therefore W|u| ~ √L.
  - Check (asm_n57v_check.py): ∫Φ W⁻² = 2.49, 3.62, 4.11, 4.06 at L = 10, 10², 10³, 10⁴, and W·(that) = 8.3, 36, 130, 406.
- (b) Upstream, x = (−L, 0), with g = e₁W⁻². The wake data has ∫_{|y|<R} g₁ ~ √R. The potential part gives u ~ ∫₀^∞ y₁^{−1/2}(L+y₁)⁻¹dy₁ ~ πL^{−1/2}, while W ≈ √2 L. So W|u| ~ √L.
- (c) Lateral, x = (0, L). The same mechanism gives u ~ L^{−1/2} and W ~ L. This corrects ASM_N57 §4, which used an L⁻² potential kernel; the g-kernel is 1/|z|.
- Under Ŵ (capped) it is worse, because Ŵ⁻² ~ 1/r off the wake.
- Consequence: the X seminorm "a" at k = 0 (sup W|∇ψ₀|) is not controlled by Y₀ = div(W⁻²). This is a second ‖A‖ = ∞ obstruction, alongside ASM_N57 §3, and it is NOT fixed by R-b.

## 3. What does hold [partly PROVED]
- The ∇Φ part is bounded by νC_Φ·C_I·G/W(x). So it is fine; C_I is INDICATIVE (≈ 5.29).
- The obstruction lives entirely in two places:
  - (i) the transverse slice means m₂(y₁) = ∫g₂(y₁, ·)dy₂, through diag(0, Φ);
  - (ii) the net flux ∫g, through the potential part.
- Physical forcing g = ω u in a symmetric wake has g₂ odd in y₂, so m₂ ≈ 0 at leading order.

## 4. Repair options (a design decision for the referee and asm_norm_; nothing here is proved)
- V-a: add to Y₀ the moment seminorms sup (1+|y₁|)^{3/2}|m₂(y₁)| and |∫g| (the latter paired with the D/mass border, as for ℝ(D)). With these, (i) and (ii) each give W|u| = O(1) by the same scaling; an explicit constant would need the §1 bound plus these moments.
- V-b: weaken the k = 0 velocity norm to sup|∇ψ₀|. By the §1 bound it is finite, but the constant is not yet derived. Then re-derive Lip: the ω₀u₀ flux in the k = 0 row needs W²|ω₀u₀|, and (W|ω₀|)·sup|u₀| is one W short. So V-b alone does NOT close the quadratic term; the background terms ω̄₀u₀ close only if sup W²|ω̄₀| < ∞.
- V-a looks necessary.

## 4′. [v51, final_proof 213 §3] Decision and corrections
- **Parity correction.** In Fix(S) (ω₀ odd in y) the vorticity flux g = −ũω₀ has g₁ odd and g₂ EVEN in y₂. So m₁ ≡ 0 and ∫g₁ = 0 (kills (b), (c) as constructed with g₁), but **m₂ ≢ 0**: failure (a) is not killed by Fix(S). (205 §4.1 took g₂ = ω₀u₁, which is the momentum-forcing component f₂, not the vorticity-flux g₂.)
- **V-a is insufficient.** Even with m₂ ≡ 0 imposed, sup_{|g₂|≤W⁻², ∫g₂(y₁,·)=0} W|Φ*g₂|(L,0) = 6.4, 14.9, 31.1, 56.5, 105.6, 185.1 at L = 10 … 3000 (≈ 3.4√L; scratchpad a213/zm.py, exact Φ, ν = 2/65, IND). The zero-mean part oscillates inside the Φ-width, so the moment seminorm does not help. V-a: **NOT ADOPTED**.
- **Truncated domain (adopted route).** On 1 ≤ r ≤ R with data in 1 ≤ r ≤ R: C_u^W(R) := sup W(x)∫|H(x−y)|W(y)⁻²dy ≈ 60.9 at R = 200 (IND; §1 kernel at ν = 2/65: 1/(2πr) + 0.7278e^{−ad/2}/r + 1.6081e^{−ad}/√r; split pot 2.9 / ν∇Φ 3.1 / Φ 54.9; sup at x = (R,0); a213/cuw.py).

## Status
| piece | status |
|---|---|
| exact Hess Ψ identity; kernel bound 1/(2πr) + 0.7278e^{−ad/2}/r + 1.4105e^{−ad}/√r | PROVED |
| sup W\|∇ψ₀\| ≤ C·sup W²\|g\| | FALSE (√L: wake, upstream, lateral); rate INDICATIVE-checked |
| repair V-a moments, and its constant | MISSING (design decision) |
No MORNING_RUNS entry: no computation closes this gap until the norm is redesigned. Directive: hand over computation only when absolutely sure, with referee agreement, that it closes the gap.
