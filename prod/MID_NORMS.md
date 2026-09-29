# MID_NORMS — the function-space compatibility lemmas (mid_norm_, Sept 25)

Pure mathematics. The only computation was a 1-second evaluation of two closed forms, and each is also proved below by hand.
Nothing was proposed for MORNING_RUNS.
Conventions follow ASM_THEOREM §9 and ASM_LIPSCHITZ, the accepted assembly design. The weight is W = √(1+r)·√(1+r−x₁), with r ≥ 1 and x₁ = r cos θ.
The harmonic weight is ρ^{|k|} with ρ ≥ 1. The X seminorms per harmonic are:
- a_k = sup W|∇ψ_k|;
- b_k = sup W²|∇ω_k|;
- d_k = sup W³|ω_k| for k ≠ 0, and sup W|ω₀| for k = 0.

Y is sup W³ on the k ≠ 0 vorticity rows. On the k = 0 row, Y is div(sup W²) ⊕ ℝ(mass).

## N1. Elementary weight facts [PROVED]
(a) Since 1 ≤ 1+r−x₁ ≤ 1+2r, we get √(1+r) ≤ W ≤ √((1+r)(1+2r)) ≤ √2(1+r). In particular W ≥ √2 on D = {r ≥ 1}.
(b) W is invariant under x₂ ↦ −x₂.
(c) Take p, q ≥ 0 and weights W^p, W^q. Then sup W^{p+q}|fg| ≤ (sup W^p|f|)(sup W^q|g|), with constant 1.
Since W ≥ 1, sup W^p|fg| ≤ (sup W^p|f|)(sup W^p|g|). So each sup-W^p space is a Banach algebra with constant 1.
(d) Time Wiener algebra. Take ρ ≥ 1. Then ρ^{|j+l|} ≤ ρ^{|j|}ρ^{|l|}, so Σ_k ρ^{|k|} n(Σ_{j+l=k} f_j g_l) ≤ (Σρ^{|j|}n(f_j))(Σρ^{|l|}n(g_l)) for any submultiplicative n.
**This fails for ρ < 1.** A decaying harmonic weight is not an algebra weight. Keep ρ ≥ 1 exactly as ASM §8.3 states.

## N2. The bilinear term is bounded X × X → Y with constant 1, row by row [PROVED]
Write B(h, k) = ∇^⊥ψ_h·∇ω_k in harmonic k = j + l. Pointwise, |B_{j,l}| ≤ |∇ψ_j||∇ω_l|.
- **k ≠ 0 rows (weight W³).** For every (j, l), W³|∇ψ_j||∇ω_l| ≤ (W|∇ψ_j|)(W²|∇ω_l|) ≤ a_j b_l. This includes j = 0 or l = 0, since a₀ and b₀ carry the same weights W and W². No W is left over, so the §8.4 inconsistency does not recur.
- **k = 0 row, divergence form.** J(ψ, ω) = ∇·(ω∇^⊥ψ), because div ∇^⊥ψ = 0. Take the flux g_{j,−j} = ω_j∇^⊥ψ_{−j}. Then W²|g| ≤ (W|ω_j|)(W|∇ψ_{−j}|) ≤ d_j a_{−j}, because W³ ≥ W for j ≠ 0.
  - The divergence form has **no mass**: the flux of g through |x| = ρ₀ is at most ‖W²g‖_∞·∮W⁻² ds, and ∮W⁻² ds = ∫₀^{2π}(1+ρ₀(1−cos θ))^{−1}ρ₀ dθ/(1+ρ₀) = 2πρ₀/((1+ρ₀)√(1+2ρ₀)) → 0.
  - So Reynolds-stress data never feed the ℝ(mass)/D direction. This confirms ASM §9.2.
- **Ω-row term.** Ω·ik·ω_k gives |Ω|·ρ^{|k|}|k|W³|ω_k|, which is the c·d product of ASM §9.1.

Combining with N1(d): ‖B(h, k)‖_Y ≤ a_h b_k + c_h d_k (+ the flux version on k = 0). This reproduces ASM §9.1 with every constant equal to 1, and confirms Lip(DF) ≤ 2 in the sum norm on the interior rows.

## N3. Biot–Savart in these weights (Lemma 2′, quantitative)
(a) **C_BS = ∞ for k ≠ 0 as well, not only for k = 0 [PROVED].** Here C_BS means a bound of sup W|∇^⊥Δ⁻¹ω| by sup W³|ω|.
- Exact integral: ∫₀^{2π}(1 + r(1−cos θ))^{−3/2} dθ ≍ r^{−1/2}, so ∫_{|x|<ρ₀} W^{−3} dx ≍ log ρ₀.
- Take ω = χ W^{−3} ≥ 0 supported in the wake sector x₁ > 0. The field seen upstream at x = (−ρ₀, 0) is dominated by the enclosed mass, so |v(x)| ≳ log ρ₀/ρ₀. There W ≈ √2 ρ₀, which gives W|v| ≳ log ρ₀ → ∞.
- A single harmonic cannot fix this: its mass constraint is not part of the norm.
- **Consequence:** carrying ∇ψ in X (ASM §9.1) is *necessary*, not just convenient. The burden sits on the linear inverse, which must bound W|∇ψ_k| for every k. This is ASM N5.7 for k = 0, and the analogous item for k ≠ 0 is part of the certificates.
(b) **ψ/r is controlled by the ∇ψ seminorm [PROVED].** In Fix(S) every ψ_k is odd in θ (N4). ψ is constant on the wall, so ψ_k = 0 on r = 1. Integrate radially, using W ≥ √(1+s):
  |ψ_k(r, θ)| ≤ a_k ∫₁^r (1+s)^{−1/2} ds = 2a_k(√(1+r) − √2).
  So **sup|ψ_k|/r ≤ (√2 − 1)·a_k = 0.41421·a_k**. The maximum is attained at r = 2 + 2√2, and this is exact calculus. The old D3 output norm sup|ψ|/r is therefore dominated by the new X, and every D3/GALDI statement made in the old norm transfers.
(c) **Velocity.** |u − e₁| = |∇^⊥ψ| ≤ a W⁻¹ ≤ a(1+r)^{−1/2}. This is Lemma 2′'s conclusion, now given by the norm itself with constant 1 (leaf T3).

## N4. Fix(S) invariance of the full map, including the DtN rows [PROVED, with one discrete check named]
S: (x₁, x₂, s) ↦ (x₁, −x₂, s + π) in the rescaled time s = Ωt. The time shift is independent of Ω. Let R be the reflection θ ↦ −θ. Velocity is a vector, so ψ and ω are pseudoscalars: (Sψ)_k = −(−1)^k ψ_k∘R, and the same holds for ω.
Scalars (Ω, D) are acted on trivially.
Fix(S): ψ_k and ω_k are odd in θ for k even, and even in θ for k odd.
For k = 0 the harmonic is odd in θ (ψ₀ odd), which gives zero lift and zero circulation, as in CRUSH §1.

Term-by-term equivariance, F(Sx) = S F(x):
- **Δ, ∂₁ and the uniform stream ψ_∞ = x₂** (which is pseudo: −(−x₂) = x₂). Δ and ∂₁ commute with R, and ∂_s commutes with the shift.
- **The J term.** J(ψ∘R, ω∘R) = −J(ψ, ω)∘R, and the two pseudo-signs give one net pseudo-sign. Harmonic indices add, and (−1)^j(−1)^l = (−1)^k.
- **The coordinate map θ = φ − a(ξ) sin φ.** It is odd in φ, so R acts as φ ↦ −φ on the computational grid, and the metric terms θ_φ (even) and θ_ξ (odd) keep parity.
- **The wall rows** ψ = 0 and ∂_rψ = 0 are R-invariant.
- **DtN rows (continuous).** Λ_k is the Dirichlet-to-Neumann map of the exterior problem (ikΩ + ∂₁ − νΔ) on |x| > R with decay at infinity.
  - The operator, the domain and the radiation condition are all R-invariant, so uniqueness of the exterior solution gives Λ_k∘R = R∘Λ_k.
  - This holds even though Λ_k is **not** a θ-Fourier multiplier (∂₁ breaks rotation invariance).
  - The steady k = 0 ψ-row Biot–Savart correction of D3 §end is R-equivariant by the same uniqueness argument.
  - Reality gives Λ_{−k} = conj(Λ_k).
- **The phase row** ⟨ω₁, ∂_s ω̄₁⟩ with ω̄ ∈ Fix(S). Both factors pick up the same sign (−1) and R is measure-preserving, so the row is S-invariant. It is a scalar, as required.
- **The D row** (drag) is R-even and time-shift invariant.

So F maps Fix(S)∩X into Fix(S)∩Y. S is an isometry of X and of Y by N1(b), because ρ^{|k|} and sup norms are R-invariant. So Fix(S) is closed, and NK can be posed on it. A is only needed as an operator on the subspace, and no equivariance of A is required.
**Discrete check (not a computation for the morning, a code-reading item for spec_/nk_):** the assembled DtN matrix must satisfy P Λ_k P = Λ_k, where P is the φ ↦ −φ grid permutation. Collocation grids symmetric about φ = 0 do this automatically if _lam_exact resamples on the same grid. Otherwise Fix(S) is broken at the discrete level at O(interpolation error), and that must go into the residual.

## N5. Finite-block / tail norm equivalence (Bernstein) [PROVED constants; one coupling GAP found]
Split in **time only**: P = harmonics |k| < k₀, and Q = the rest, as in MID_LEMMA1. The time-Fourier projection is orthogonal in L²(s) and commutes with every spatial operator.
The Chebyshev × mapped-Fourier split in space is *not* orthogonal in the physical measure dx = r²(L/2)θ_φ dξ dφ, where ln r = (ξ+1)L/2 and L = ln R. The Jacobian ratio is ≥ 2R²/δ_min ≈ 8e5 at R = 100. So spatial truncation must stay inside the finite-approximation error of each block, **not** in the P/Q norm split.

Constants on the finite span. Here n ≤ N is the Chebyshev degree in ξ, |m| ≤ M, and |k| < k₀:
- Chebyshev sup ≤ Legendre L²: ‖p‖_∞² ≤ ((N+1)²/2)‖p‖²_{L²(dξ)}. This is the Christoffel function Σ(2n+1)/2·P_n(1)².
- Fourier: ‖Σ_{|m|≤M} a_m e^{imφ}‖_∞² ≤ ((2M+1)/2π)‖·‖²_{L²(dφ)}.
- Physical L² ⇒ computational L²: ∫|f|² dξ dφ ≤ (2/(L δ_min))‖f‖²_{L²(D_R)}, with δ_min = 1 − max a(ξ) (≈ 0.025 at R = 100).
- Sup-weighted ⇐ L² on D_R: sup W^p|f| ≤ W_max^p sup|f|, with W_max = √((1+R)(1+2R)) = 142.48 at R = 100. **For p = 3 this factor is 2.9e6: large, but explicit.**
- Markov/Bernstein for the gradient on the span: ‖∂_ξ p‖_∞ ≤ N²‖p‖_∞ and ‖∂_φ g‖_∞ ≤ M‖g‖_∞, with ∂_r = (2/(L r))∂_ξ and r⁻¹∂_θ = (r θ_φ)⁻¹∂_φ.
- Sup-weighted ⇒ L² (P → Q direction, used by 𝒞): ‖f‖_{L²(D)} ≤ (sup W²|f|)·(∫_D W⁻⁴)^{1/2}. Exact: ∫₀^{2π}(1+r(1−cos θ))^{−2} dθ = 2π(1+r)/(1+2r)^{3/2}, so ∫_D W⁻⁴ ≤ 2π∫₁^∞(1+2r)^{−3/2} dr = 2π/√3. **The constant is ≤ 1.905** (the numerical value 1.716 was checked by quadrature).
  - Hence 𝒞 = Q B(x̄, ·): P → L²(Q) is bounded by explicit orbit sups, e.g. ‖v̄_j·∇ω_P‖_{L²} ≤ ‖v̄_j‖_∞ · 1.905 · b_P. Note that ∇ψ_P ∉ L² in general (W⁻² is not integrable), so the u_h·∇ω̄_j term must use ‖W⁻¹∇ω̄_j‖_{L²}. That is finite because ω̄_j (j ≠ 0) decays exponentially in the wake.

**GAP (new, honest): ℬ = P B(x̄, ·): Q → Y_P is unbounded in the max-norm of ROUTE_B_RESIDUAL r7.**
- The tail lives in H¹-in-time with spatial H² at best (L²(D(A)), MID_LEMMA1). ∇ω_h ∈ H¹ ⊄ L^∞ in 2D, so v̄·∇ω_h has no sup-W³ bound.
- Bernstein cannot help, because h_Q is not in a finite span. The harmonics involved are k₀ ≤ |k| < k₀ + K, but they are spatially infinite-dimensional.
- Remedy (math, stated but not proved here):
  - Write the P-row coupling in divergence form, v̄·∇ω_h = ∇·(v̄ ω_h), and use H²(ℝ²) ⊂ L^∞ with the explicit Fourier constant ‖f‖_∞ ≤ ‖(1−Δ)f‖_{L²(ℝ²)}/(2√π) [PROVED for ℝ²].
  - Then ‖ℬh‖ ≤ sup W^p|v̄_j| · E · ‖ω_h‖_{H²}, where E is the extension constant from D to ℝ² (**MISSING**, not explicit).
  - This requires the k ≠ 0 P-rows to accept div(sup-weighted) data, i.e. the P certificates must invert from a divergence-form data space, as k = 0 already does.
  - Alternative: use the Schur form 𝒜 − ℬ𝒟⁻¹𝒞, bounding 𝒜⁻¹ℬ by elliptic smoothing.
- Either way it is one more certificate-level constant. Assign it to asm_/ccert_.

## Summary
| item | status |
|---|---|
| Weighted sup algebras, constant 1; ρ ≥ 1 needed | PROVED |
| J: X × X → Y row-wise, constant 1; k = 0 divergence flux has zero mass | PROVED |
| C_BS = ∞ also for k ≠ 0 (so ∇ψ ∈ X is necessary) | PROVED |
| sup\|ψ\|/r ≤ (√2−1) sup W\|∇ψ\| in Fix(S) | PROVED |
| Fix(S) equivariance incl. Oseen DtN (uniqueness), phase, D | PROVED; discrete PΛP = Λ is a code-reading check |
| Bernstein/Christoffel constants, ∫W⁻⁴ ≤ 2π/√3 | PROVED |
| ℬ: tail → sup-weighted P rows | **GAP**: needs div-form P data + extension constant E |
