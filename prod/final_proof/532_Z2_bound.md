# 532 — A-priori bound for Z₂,s = sup‖D²Φ_T[v, v]‖/‖v‖² in L²: the duality/dissipation form, Z₂ ≤ 2c_L·Φ*·Γ/ν

## Setting
- y(t) = DΦ_t v solves y′ = L(t)y.
- w(t) = D²Φ_t[v, v] solves w′ = L(t)w + 2Q(y), with w(0) = 0 and Q(y) = −P(y·∇y).
- Velocity L², with no-slip at the wall. All fields are divergence-free.

## Route A — pointwise Gronwall: killed
d/dt ½‖w‖² ≤ −(ν/2)‖∇w‖² + σ′‖w‖² + 2⟨y·∇w, y⟩. Here σ′ = sup(e − a)₊ = 1.05 (530) is the worst compressive strain left after the Hardy allowance.
Over T = 16.4 this gives e^{σ′T} = e^{17} per factor. A-priori energy Gronwall with sup strain is useless. The real flow has multipliers ≤ 1 because
the strain is not aligned with the perturbation for long, and only a computed propagator sees that.

## Route B — smoothing in sup-in-time form: about 10², not enough
‖w(T)‖ ≤ 2∫‖Φ(T, s)‖_{H⁻¹→L²}‖Q(y)‖_{H⁻¹}ds, using ‖Q(y)‖_{H⁻¹} ≤ ‖y‖₄² ≤ c_L‖y‖‖∇y‖ and parabolic smoothing ≈ Φ*(2eν(t − s))^{−1/2} at both ends.
This gives Z₂ ≤ 2c_LΦ*³π/(2eν).
- The Ladyzhenskaya constant, sharp from the 2D Weinstein constant (‖f‖₄⁴ ≤ (2/‖Q‖₂²)‖f‖²‖∇f‖², with ‖Q‖₂² = 11.70) and applied componentwise:
  c_L = √(2·2/11.70) = **0.585**, against the usual √2.
- With Φ* = 1.8: Z₂ ≤ 2·0.585·5.83·3.14/(5.44·0.04) ≈ **99**. The smoothing constant at the endpoints is also not rigorous for the full L(t).

## Route C — duality plus dissipation integrals: the right form
For unit φ, let ψ(s) = Φ(T, s)*φ, the adjoint, run backward. Then
  ⟨w(T), φ⟩ = 2∫₀ᵀ⟨Q(y), ψ⟩ds = 2∫₀ᵀ⟨y·∇ψ, y⟩ds,
which is skew in the last two slots because div y = 0 and y = 0 on the wall. So
  |⟨w(T), φ⟩| ≤ 2c_L ∫‖y‖‖∇y‖‖∇ψ‖ds ≤ 2c_L·sup_s‖y‖·(∫‖∇y‖²)^{1/2}(∫‖∇ψ‖²)^{1/2},

  **Z₂,s ≤ 2c_L·Φ*·√(Γ·Γ*)/ν**, where
- Γ = sup_{‖v‖=1} ν∫₀ᵀ‖∇Φ(s, 0)v‖²ds is the forward dissipation over one period;
- Γ* is the same for the adjoint;
- Φ* = sup_{s,v}‖Φ(s, 0)v‖.

Each of these is the top eigenvalue of a computable quadratic form on the period: a Rayleigh quotient that the stepper can Lanczos.
There is no ν⁻¹ smoothing singularity and no Gronwall exponential.
- **Energy identity check:** Γ = ½(‖v‖² − ‖y(T)‖²) + ∫⟨y·∇U, y⟩. So Γ is O(1) unless the stretching integral is large. The crude bound
  ½ + σ′TΦ*² ≈ 57 would give Z₂ ≈ 3000, which is too much. **The computed Γ is needed.**
- Expected size: the Krylov multipliers ≤ 1 and the period-averaged stretching is small, so Γ ~ 0.5–2. Then
  **Z₂ ≈ 2·0.585·1.8·(0.5–2)/0.04 ≈ 26–105.**
  - This is consistent with the measured 0.33, which is below the bound as it must be.
  - The NK requirement is 2Y₀bZ₂ < (1 − Z₁)²: 2·4e-5·17·Z₂ < 0.25 needs **Z₂ < 180**. Route C with computed Γ, Γ* meets it with 2–7× margin.

## What becomes rigorous, and how
- Φ*, Γ and Γ* are suprema over the infinite-dimensional space. Each is a finite-dimensional top eigenvalue plus a tail.
- The tail decays at rate νκ² − σ′ (530): it is coercive past the local κ_c, so its contribution to Γ is ≤ ½ + small.
- Lanczos on the stepper, with interval validation, gives the finite part. This is the same machinery as b_s (the bordered (I − M)⁻¹).
- **So every NK constant in the shooting form reduces to top eigenvalues/singular values of period-map quadratic forms on about 1e4 adaptive dofs, plus coercive tails.**

## Next
Measure Γ and Φ*: Lanczos on ν∫‖∇Φv‖² over the RO = 60 model. integ6c needs to accumulate ∫‖ω‖² ds, which it already computes per step for E;
it needs an enstrophy line. Each Lanczos step is one period, about 3 min. About 8 steps → 25 min.
