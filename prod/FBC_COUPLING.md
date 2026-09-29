# FBC_COUPLING — the tail → finite coupling ℬ (item ff5-bcoupling, prefix fbc_)

Pure mathematics. The only computation was a few seconds spent re-evaluating the closed formula for r₊ from FFT_TAIL §1.3.
**There is no MORNING_RUNS entry.** No small computation closes this gap, because the one new number (a₂ below) is a certificate
row of the finite block at the spectral orbit, and that orbit does not exist yet.

Markers:
- [PROVED]: a complete proof is given here.
- [INPUT]: a rigorous enclosure must come from the orbit or the certificate.
- [INDICATIVE]: an old floating-point or Re_c number.
- [OPEN]: not solved.

Route chosen: **(ii)**, a weighted-L² flux component in the finite Y. Route (i) turns out to be the special case of (ii) where
the new component's row is bounded through the old row; see §3.

Conventions follow FFT_TAIL, ASM_LIPSCHITZ and ASM_THEOREM §0:
- W = √(1+r)·√(1+r−x₁) ≥ 1.
- The finite X carries sup W|∇ψ_k| and sup W³|ω_k| per harmonic, with n_k(h) := max of these two.
- The finite Y is in divergence form, g = div F with sup W²|F| (weight-consistency item).
- The tail X is H¹ in L²_T. By FFT §2.1, ‖q‖_{H¹}² = ‖q‖² + ‖ω_q‖² exactly.

## 1. The ψ-ω form of ℬ is a divergence of an L² flux [PROVED]
The finite rows are the curl of the velocity equation. For q and u divergence-free in 2-D,

  curl[(u·∇)q + (q·∇)u] = u·∇ω_q + q·∇ω_u = div(u ω_q + q ω_u).

The Leray projector P is not needed, because curl kills gradients. So for a finite harmonic k (|k| < k₀),

  (ℬq)_k = div F_k,   F_k = Σ_{|m|≥k₀} [ ū_{k−m} ω_{q,m} + q_m ω̄_{k−m} ].

The e₁ part and ū₀ both preserve the harmonic index, so they never couple the tail to the finite side. Hence j := k−m satisfies
|j| ≥ k₀−|k| ≥ 1.

Pointwise, from the finite X norm of x̄: |ū_j| ≤ W⁻¹ n_j and |ω̄_j| ≤ W⁻³ n_j. No C_BS or C_∇ enters, because ∇ψ is in X.
Using W ≥ 1,

  |W F_k| ≤ Σ_m n_{k−m} (|ω_{q,m}| + W⁻²|q_m|),  so  ‖W F_k‖_{L²(D)} ≤ √2 Σ_m n_{k−m} ‖q_m‖_{H¹}.

Apply Cauchy–Schwarz over m. For fixed k the map m ↦ j is injective, and n_{−j} = n_j. With ‖q‖² = Σ_m ‖q_m‖²_{H¹}
(normalized Parseval):

  **max_{|k|<k₀} ‖W F_k‖_{L²} ≤ b ‖q‖_{H¹_tail},   b := 2 N₂,   N₂ := (Σ_{j≥1} n_j(x̄)²)^{1/2}.**      (1.1)

The worst row is k = ±(k₀−1), which sums over all j ≥ 1. The bound is uniform in k₀, and it is O(1), not small, for the same reason
c is (FFT §2.3).

**This bound is correct only in the weighted-L² flux norm.** It cannot hold into sup W²|F|: q ∈ H¹ does not give q ∈ L^∞ in 2-D.
That is FFT §2.4's obstruction, and it stands.

## 2. The new finite Y, and why the certificate rows still close [PROVED, given the new row a₂]
Define the finite data norm as the infimal sum over splittings of F:

  ‖g‖_{Y'} := inf { sup_k sup W²|F_k^∞| + κ₂ sup_k ‖W F_k^2‖_{L²} : div(F^∞ + F^2) = g },   κ₂ > 0 free.

Take each certificate row in turn:
- **Residual δ.** ‖·‖_{Y'} ≤ ‖·‖_Y, since F² = 0 is an admissible split. The existing δ therefore bounds the new one. **Unchanged.**
- **Z₂ (Lipschitz).** B(h,h) for finite h lands in the old component, with Lip ≤ 1 by ASM_LIPSCHITZ. **Unchanged.**
- **Inverse / Z₀.** Put a := ‖𝒜⁻¹‖_{Y→X}, which is the existing row, and **a₂ := sup ‖𝒜⁻¹ div F²‖_X / sup_k‖W F²_k‖_{L²}**.
  Then ‖𝒜⁻¹‖_{Y'→X} ≤ max(a, a₂/κ₂).
  Likewise ‖I − Ā𝒜‖ on Y' is the maximum of the old ρ and the analogous ρ₂ on the flux-L² component.
  Only a₂ (and ρ₂) are new.
- **Coupling.** ℬ: H¹_tail → Y' has norm ≤ κ₂ b.

So the Schur product is θ = ‖𝒜⁻¹ℬ‖·c·d ≤ (a₂/κ₂)(κ₂ b) c d = **a₂ · b · c · d**. κ₂ cancels, as it must.

With a₂ finite, the finite certificate closes in Y' exactly when it closes in Y. For the Newton–Kantorovich (NK) conditions, a is
replaced by max(a, a₂/κ₂), and κ₂ can be chosen to make that equal to a.

## 3. a₂ is finite on the discrete finite block, with an explicit crude bound [PROVED for a cell-average restriction]
The finite block is a discretization. Let its data restriction Π be the cell average on cells K_i of area A_i. For a finite-volume
or Galerkin-type scheme this is a choice of scheme, not an approximation. Then

  |ΠF|_i ≤ ‖F‖_{L²(K_i)}/√A_i ≤ ‖W F‖_{L²}/(√A_i · min_{K_i} W),

so

  **a₂ ≤ a · η,   η := max_i (max_{K_i} W²)/(min_{K_i} W · √A_i).**

This is route (i) in its crudest form: it composes the smoothing of 𝒜⁻¹ with a discrete inverse inequality.

For the old log-polar 64×32, R = 100 grid, η ≈ 20 [INDICATIVE]:
- at r ≈ 1, W ≈ 2.4 and √A ≈ 0.12;
- at large r, W/√A → √2/√(Δ ln r · Δθ) ≈ 12.

η grows like 1/h under refinement. The spectral grid's η (a Chebyshev–Fourier inverse inequality, ~N_ξN_φ) is far worse.
**So a·η proves boundedness but is useless for size.** The real target is the direct row a₂.

a₂ can be computed from the certificate matrices as a max over rows of the ℓ² norm of the finite inverse applied to the discrete
divergence of flux and rescaled by the weights. That needs Ā at the spectral orbit, which does not exist, so **no MORNING_RUNS
entry is proposed**.

## 4. Evaluation of θ = a₂·b·c·d
**d must be ‖𝒟⁻¹‖_{L²→H¹}, not r₊.** ℬ consumes the H¹ norm of the tail (1.1), and c feeds tail data in L². Using r₊ (L²→L²)
would under-state θ by a factor of 8–15. Both are listed below.

Inputs:
- N₂ ≈ 1.0 [INDICATIVE]. The old FD orbit has n₁ ≈ 1 with harmonic ratio ~0.06.
- b = 2N₂ ≈ 2.0 [INDICATIVE value; the formula is PROVED].
- c ≈ 2.5 [INDICATIVE]. This is the FFT §2.3 formula with C_BS = C_∇ = 1, ρ = 1 and Σn_j ≈ 1.06. The C_∇ step is itself unverified
  in the current X, which has no pointwise ∇u.
- a₂ is [INPUT/MISSING]. The column θ_a uses the planning value a = 150 (NIGHT_LOG) as a stand-in for a₂, which is optimistic.
  The column θ_η uses a·η = 3000.
- d uses the C2 and C3 inputs of FFT_TAIL §3 [INDICATIVE]: a, G_s, w_∞, G_t are Re_c field values, not sup_t enclosures.

| k₀ | C2 r₊ | C2 d_{H¹} | C2 θ_a | C2 θ_η | C3 r₊ | C3 d_{H¹} | C3 θ_a | C3 θ_η |
|---|---|---|---|---|---|---|---|---|
| 42 | 1.10 | 15.1 | 1.1e4 | 2.3e5 | 3.69 | 44.1 | 3.3e4 | 6.6e5 |
| 44 | 0.82 | 11.8 | 8.9e3 | 1.8e5 | 1.75 | 23.0 | 1.7e4 | 3.5e5 |
| 45 | 0.72 | 10.7 | 8.0e3 | 1.6e5 | 1.38 | 18.8 | 1.4e4 | 2.8e5 |
| 46 | 0.65 | 9.8 | 7.3e3 | 1.5e5 | 1.14 | 16.0 | 1.2e4 | 2.4e5 |
| 48 | 0.53 | 8.4 | 6.3e3 | 1.3e5 | 0.84 | 12.5 | 9.3e3 | 1.9e5 |
| 50 | 0.45 | 7.4 | 5.6e3 | 1.1e5 | 0.66 | 10.3 | 7.7e3 | 1.5e5 |

Even with r₊ in place of d (not legitimate), C2 at k₀ = 50 gives θ ≈ 340.

**Requirement for θ < 1:** a₂ < 1/(b·c·d) ≈ 0.027 (C2, k₀ = 50) and ≈ 0.019 (C3, k₀ = 50). A finite block that contains the
near-Hopf mode will not meet that. **The Schur product does not close at k₀ = 42–50 by 3½–4 decades (θ_a), or 5 decades with the
proved bound a·η.** This agrees with the negative result of coupled-beta and schur-timecut.

Why, structurally: b and c are both O(1). Harmonic k₀−1 couples to k₀ through ū₁, and neither factor carries a small parameter.
Only d decays, and only like 1/√(k₀Ω) in H¹ because of the √(r₊/ν) floor (FFT §3). Closure would need k₀ in the hundreds to
thousands, or a coupling structure in which ℬ𝒟⁻¹𝒞 is estimated as one operator. For example, only the ū₁ band near the cut
matters, so a block recursion over harmonics near k₀ could replace the product of norms.

## 5. Status
- **PROVED:**
  - The ψ-ω divergence form of ℬ (no Leray P needed).
  - b = 2N₂ into the weighted-L² flux norm, with constants 1 (no C_BS or C_∇).
  - The Y' construction: δ and Z₂ are unchanged, the only new rows are a₂ and ρ₂, and κ₂ cancels in θ = a₂bcd.
  - a₂ ≤ aη for a cell-average restriction.
  - θ is defined; FFT §2.4 is closed as a definition question.
  - Correction: the d in θ must be the L²→H¹ tail constant, not r₊.
- **INPUT:** a₂ and ρ₂ (a new finite certificate row at the spectral orbit); n_j(x̄) and hence N₂; c's inputs; the sup_{t,x}
  constants in d.
- **INDICATIVE:** every number in §4, and η ≈ 20.
- **RESULT (indicative):** θ ≈ 10⁴ at k₀ = 42–50 with a₂ ≈ 150, and ≈ 10⁵ with the proved aη. The product-of-norms Schur closure
  fails; it needs a₂ ≲ 0.02.
- **OPEN:** a structured (non-product) estimate of ℬ𝒟⁻¹𝒞, and a C_∇-free c in the current X.
- **MORNING_RUNS:** none. No small run closes a gap here. Even a computed a₂ would not rescue θ unless it is below 0.03.
