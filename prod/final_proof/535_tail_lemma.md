# 535 — Rigorous tail lemma for the shooting form: Stokes-spectral cut, the decay rate, the creation (commutator) term, and the two-level scheme

## The cut
P_N is the spectral projector of the Stokes operator A_S on the computational domain onto eigenvalues λ ≤ κ_c²; P_T = I − P_N.
- Exact Poincaré on the tail: ‖∇y_T‖² ≥ κ_c²‖y_T‖².
- Weyl count for a div-free field on area |Ω| ≈ π·48² ≈ 7.2e3: N(κ_c) ≈ |Ω|κ_c²/(4π) ≈ 576·κ_c².
- A global spectral cut is cleaner than the adaptive cut of 534. The price is that it must satisfy the worst, near-body, strain condition everywhere.

## Lemma 1 (tail decay; proved)
For y_T in Ran P_T:

  ⟨L y_T, y_T⟩ ≤ −ν‖∇y_T‖² + ∫e|y_T|²
            ≤ −ν‖∇y_T‖² + (ν/2)‖∇y_T‖² + σ′‖y_T‖²
            ≤ −(νκ_c²/2 − σ′)‖y_T‖² =: −ρ‖y_T‖².

- The second line uses Hardy, ∫ν/(8(r − 1)²)|y|² ≤ (ν/2)‖∇y‖², and σ′ = sup(e − a)₊ = 1.05 (530).
- **Decay needs κ_c > √(2σ′/ν) = 7.2.**
- At κ_c = 10: ρ = 0.95, and one period gives **e^{−ρT} = e^{−15.6}**. N ≈ 5.8e4.

## Lemma 2 (tail creation; the commutator)
Write P_T L y_N = [P_T, L]y_N, since P_T y_N = 0 and the parts of L that commute with A_S drop out.
- The viscous part commutes exactly.
- The advection part gives [P_T, U·∇]. For a smooth U this is order 0 in the interior, of size ‖∇U‖_∞. The boundary layer breaks the symbol
  calculus, so near the wall the bound is ‖∇U‖_{L∞}·C_bdry with C_bdry = O(1). It is not small.
- The stretching part is order 0, bounded by ‖∇U‖.

**Duhamel on the tail:** ‖P_T Φ(T, 0)P_N‖ ≤ ∫₀ᵀ e^{−ρ(T−s)}‖[P_T, L]‖‖Φ(s, 0)‖ds ≤ C·‖∇U‖_∞·Φ*/ρ.
With ‖∇U‖_∞ = 6.5 at the wall: **6.5·1.6/0.95 ≈ 11 at κ_c = 10. Not small.** For ≤ 0.02 one would need ρ ≈ 500, κ_c ≈ 160, N ≈ 1.5e7.
**A single-level rigorous Z₁ is therefore not affordable.** This is the dynamic version of 528's obstruction, with the sup of |∇U| in place of |U|/ν.
It is much milder, but still fatal at one level.

The measured band→tail scattering (534: 3e-3 at m > 64 for smooth input) shows that the true ‖P_T M P_N‖ on smooth inputs is small. The commutator
bound is sharp only for band inputs that sit at the cut.

## The fix: a two-level (buffered) scheme, which is standard in validated numerics
- Compute M on a buffered space N′ ⊃ N, with κ_c′ = 2κ_c. Its validated integration gives P_{N′∖N} M P_N directly, which is small because band
  inputs are smooth on the N′ scale.
- Use Lemma 2 only for the far tail, P_{T′} M P_N with T′ = I − P_{N′}. The creation term then acts on the near-cut part of N′, which the validated
  computation shows to be small (ε_buf), so the far-tail contribution is ≲ C‖∇U‖Φ*·ε_buf/ρ′.
  Here ρ′ = ν(2κ_c)²/2 − σ′ = 7, so the factor is 6.5·1.6/7 ≈ 1.5.
- **Condition:** ε_buf ≲ 0.01. With smooth-input data scattering at about 3e-3 per period at angular 64 → 96 in the r ≈ 48 region, and steeper at
  κ = 10 → 20, this is plausible.

**Sizes:** κ_c = 10 (N ≈ 5.8e4) for the band where (I − M_N)⁻¹ is formed. The buffer is κ_c′ = 20 (N′ ≈ 2.3e5) and is only integrated: one
validated trajectory per band basis direction is too many, but the operator norm is all that is needed, via Lanczos on P_{N′∖N}MP_N, about 20 period runs.

## Z₁ with the two-level scheme
Z₁ ≲ ‖A_N‖·(‖P_{N′∖N} M P_N‖ + 1.5·ε_buf) + ‖P_T M P_T‖. Using e^{−15.6} for the last term, ‖A_N‖ ≤ 17, and ε_buf, ‖P_{N′∖N}MP_N‖ ≤ 5e-3 (plausible):
**Z₁ ≲ 17·0.0125 ≈ 0.2.** The NK condition (1 − Z₁)² = 0.64 > 0.06 holds.

## Updated work list for a proof
1. A validated integrator on the Stokes-eigenbasis space N′ (κ_c′ = 20, about 2e5 dofs). This is the big engineering item.
2. Lanczos for ‖P_{N′∖N}MP_N‖ and ε_buf: computed, then validated.
3. The constant C_bdry in Lemma 2 near the wall. Pure analysis: the commutator of a Stokes spectral projector with the boundary-layer advection field.
4. b, Γ, Γ*, Φ* as top eigenvalues on N (533/534).
