# Route B — the last items, reduced (Sept 25, part 2)

## 1. A₁(25) is NOT a certificate output — it is exact data of the approximate orbit

In Newton–Kantorovich, every operator bound is taken at the approximate solution x̄ (the numerical orbit), not at the unknown true solution. The Lemma A coupling enters the bound on DF(x̄)⁻¹, so the amplitude it needs is

  A₁ = sup_{r=25} |v̄₁|,

a finite evaluation of a known trigonometric-polynomial field on one ring. Its value is exact up to rounding. The true solution's A₁ never enters: the NK radius absorbs the difference through the Lipschitz term.

**Result:** the item disappears. The dependency "A₁ from C3" was circular only in appearance.

## 2. C3 reduced to a block-diagonal Neumann argument

Write DF(x̄) = 𝔇 + 𝔒, where
- 𝔇 = diag(L_k) is the single-harmonic operators about the mean flow v̄₀;
- 𝔒 is the harmonic coupling through v̄_j, j ≠ 0.

If ‖𝔇⁻¹𝔒‖ ≤ θ < 1, then ‖DF⁻¹‖ ≤ ‖𝔇⁻¹‖/(1 − θ).

- **Coupling.** ‖𝔒‖ ≤ 2 Σ_{j≥1} (‖v̄_j‖_∞‖∇·‖ + ‖∇v̄_j‖_∞), in the certificate norms. The numerical orbit gives |ω̄_k| ratios of about 0.12 per harmonic, so Σ_j is geometric. With Fix(S), only same-parity couplings survive.
- **Core.** Instead of a large coupled core, take the core to be just {0, 1} (in Fix(S): v₀ symmetric, v₁ antisymmetric) and put k ≥ 2 into 𝔇. The core block is small, because Fix(S) halves each unknown count. θ then only has to beat the v̄₂/v̄₁ ≈ 0.12 coupling times ‖L_k⁻¹‖ for k ≥ 2.
- **k ≥ 2 blocks: tail.** For k > k₀ = ⌈Y₀/Ω⌉, Lemma 1 made quantitative gives an explicit L²-resolvent bound with no computation:

  ‖(ikΩ − L)⁻¹‖ ≤ 1 / (kΩ − Y₀(1 + δ)) · (1 + O(δ⁻¹)).

  This follows from the imaginary-part energy identity with ‖∇v‖² ≤ (G_s‖v‖² + ‖f‖‖v‖)/ν. Here Y₀ = 12.8 (Λ-fixed mean flow: G_s = 2.84, ‖U‖ = 1.18, ‖ω‖ = 6.35), so k₀ = 36.
- **k ≥ 2 blocks: middle band 2 ≤ k ≤ 35.** These still need one resolvent certificate each. Two reductions:
  - Fix(S) restricts each block to one parity, halving its size.
  - Monotonicity lets certificates be skipped. The Λ-fixed sweep numbers grew smoothly, 18 → 100 over k, which suggests an explicit interpolation bound between certified k's. The resolvent is analytic in λ with ‖∂_λ L⁻¹‖ ≤ ‖L⁻¹‖², so a certified bound b_k at kΩ covers the whole disc |λ − ikΩ| < 1/(2b_k) with bound 2b_k. With b ≤ 100 that disc has radius only 0.005 ≪ Ω, so it does not skip integers. **Honest: the middle band stays ~34 certificates** (each ~10 s in Fix(S) at 64×48, ≈ 6 min total). This is the one computation that mathematics does not remove.

## 3. The spatial-truncation residual of x̄ — reduced to the ladder decay

The continuum residual of x̄ has two parts:
- **(a) Harmonic truncation.** The omitted terms Σ_{j+l = k, |j|,|l| ≤ K, |k| > K} v̄_j v̄_l are explicit products of known fields: a finite evaluation, no solve.
- **(b) Spatial discretization.** Handled by the same d5fast residual evaluation already used for B4; its size is set by the D2 MMS rates (second order).

Neither requires new mathematics.

## 4. Assembly — the single inequality

With b_in = 29.3 (support r ≤ 25, R = 200), η_in = 0.13 (tail per Lemma C, summable), and K_ext(25) = 2.4:

  ‖L₀⁻¹‖ ≤ 29.3 / (1 − 0.13·Σ2^{−j/2}) + 2.4·A₁²·29.3 ≈ 29.3/(1 − 0.44) + 70·A₁² ≈ 52 + 70A₁².

Everything in this formula is known except A₁², which §1 makes an evaluation of the numerical orbit at r = 25. **Correction: the budget is NOT automatically fine.** The NK condition is 2‖DF⁻¹‖²·Lip·‖F(x̄)‖ < 1, and the ‖F(x̄)‖ that counts is the CONTINUUM residual: truncation plus discretization, §3. It is not the 10⁻¹² discrete residual.

With ‖DF⁻¹‖ ≈ 50–100, the condition needs ‖F(x̄)‖ ≲ 10⁻⁴/Lip. So the real remaining quantitative risk is the discretization residual of x̄ at 64×48. It may force a finer grid (and hence a bigger middle-band cost) or a residual-reducing refinement of x̄ (a posteriori interpolation onto a finer mesh). This is the true bottleneck, and it should be estimated first, cheaply, from the D2 MMS rates.

## Net remaining work

1. The orbit on the fixed code (running now).
2. The middle-band certificates, k = 2…35 in Fix(S): ~6 min, the only irreducible computation.
3. Evaluating A₁ and the truncation residual from x̄: pure evaluation, seconds.
4. The core {0, 1} block certificate: one run.
