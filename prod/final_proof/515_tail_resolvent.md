# 515 — The high-m resolvent lemma: proved, but too weak; plus a correction to 514 and the Z₁ band-edge problem

## Correction to 514
514 said ν m²/r² "beats advection by 6×". **That is backwards.** At m = 200, r = 50: ν m²/r² = 0.64, while the advective rate m|U|/r ≈ 4. Advection is 6×
*larger*. Diffusion dominates only for m ≳ U r/ν ≈ 1250 at r = 50 (the angular mesh Péclet number). A tail treated as "diagonal-dominant parabolic"
would need M ~ 1e3. That is not available.

## Lemma (tail-block energy bound): PROVED
Let L_hh = P_h(∂_t + U·∇ − νΔ)P_h on fields supported in 128 < |m| ≤ M', r ∈ [r₁, R], Dirichlet ends, div U = 0. Then
⟨U·∇u, u⟩ = 0, and ∂_t is skew on periodic functions. So for L_hh u = f, ν‖∇u‖² = Re⟨f, u⟩ ≤ ‖f‖_{H⁻¹}‖u‖_{H¹}. Using ‖u‖ ≤ (r/m)‖∇u‖ on the
band gives **‖u‖_{H¹} ≤ (1 + (R/129)²)^{1/2}/ν · ‖f‖_{H⁻¹} ≈ 1.1/ν**. Advection drops out exactly because it is skew. The P_h projection of U·∇ is not exactly
skew because of band-edge leakage, but the leak is bounded by the coupling below.

**Value.** Y₀(tail) ≤ (1.1/ν)·‖F_tail‖_{V′} = 27.5 × 1.8e-4 ≈ **5e-3**. The δ-solve's actual response is δψ ≈ 1.3e-6, which is |∇δu| ~ (m/r)²δψ ≈ 2e-5. **The energy
bound loses about 250×**. It ignores that transport carries the response out of [40, 60] in about 20 time units, and that the forcing is not aligned with the
least-damped direction.

With Y₀ = 5e-3, 2Y₀bL = 2·5e-3·300·4 = 12, which **fails**. So 514's "passes with 10×" rests on Y₀ ~ 1e-5, and that is still an *estimate*.

## The Z₁ band-edge problem (structural)
A block-diagonal A = diag(A_N, A_∞) has Z₁ ⊇ ‖A_N L_{lh} A_∞‖.
- U·∇ is near-neighbour in m (uniform stream: m → m ± 1, coefficient m/2r), so L_lh couples only the edge modes M+1 → M. In H⁻¹/H¹ scaling,
  ‖L_lh‖ ≲ r/M ≈ 0.4.
- With ‖A_∞‖ ≤ 1.1/ν and a worst-case ‖A_N‖ = b ≈ 300, Z₁ ≈ 0.4·27.5·300 ≈ **3e3**.

The only honest way down is to use A_N's norm **on edge-mode inputs** (small-scale data at m ≈ 128, where A_N should be about (r/m)²/ν-sized), not the
global b. That is a computable finite quantity: ‖A_N P_edge‖ from edge-mode columns of the certificate. But it does not exist yet.

## Status of the Y₀ question
- **Rigorous today:** Y₀ ≤ 5e-3 (tail energy) + in-band. That is not enough.
- **Estimated:** Y₀ ~ 1e-5 to 2e-5, from three independent indicators (514). That is enough, with 5–10× margin.
- **To make the estimate rigorous:** compute A F(x̄) with the certified inverse, including the coupling. In the monodromy route this is a validated forced
  integration with forcing F(x̄) over one period, plus the Floquet solve. Any rigorous resolvent that does not resolve the transport (energy, parabolic) loses about
  250×. So Y₀ is a certificate-side quantity, the same build as the columns of M (474, "validated integrator [O]"), not something the orbit side can close on paper.
- **Net.** The orbit side is done to the extent paper allows: Y = 2.18e-4 rigorous, Y₀ ≈ 1–2e-5 indicated. The binding item is now the validated integrator.
  It is needed anyway, and it would give Y₀ and b together.
