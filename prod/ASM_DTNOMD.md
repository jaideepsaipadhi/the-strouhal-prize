# ASM_DTNOMD — decay at infinity of ω_k, w₁, w₂ (item asm-dtnom-decay-lemma)
Pure mathematics. No computation, and no MORNING_RUNS entry. This closes the MP caveat of the referee's ASM_DTNOM review (ACCEPTED_WITH_CAVEATS, round 1).
Notation is as in ASM_DTNOM: L₀ = ∂₁ − νΔ, ν = 0.04, k ≠ 0, **Ω ≠ 0** (the NK ball Ω ∈ [Ω̄ ± r] with Ω̄ ≈ 0.45 excludes 0). g ∈ C(∂B_R) ∩ H^{1/2}.

## 0. Conjugation
Write ω = e^{x₁/2ν}φ. Then (ikΩ + L₀)ω = F becomes (Δ − κ²)φ = −e^{−x₁/2ν}F/ν, with
  κ² = A + iB,  A = 1/(4ν²), B = kΩ/ν ≠ 0,  κ the root with Re κ > 0.
Set a := Re κ. Then a² = (A + √(A²+B²))/2 > A, so **β := a − 1/(2ν) > 0**. For k=1 and Ω=0.45, β ≈ B²/(8A^{3/2}) ≈ 8.1e-3 ≈ νk²Ω², which is the dispersive wake rate.

**Definition (decaying solution)** is the unique φ ∈ H¹(r>R) with the given trace. Existence and uniqueness follow from Lax–Milgram, because Re∫(|∇φ|² + κ²|φ|²) = ‖∇φ‖² + A‖φ‖². Each K_n(κr)e^{inθ} lies in H¹, because Re κ > 0. So this class is the same as the Fourier–Bessel (DtN) solution class used in ASM_LIPSCHITZ §4. w₁ and w₂ are defined the same way, with zero trace and φ-sources (ik/ν)φ and (2ik/ν)φ₁. They equal ∂_Ω ω and ∂²_Ω ω, because the H¹ solution operator is analytic in κ².

## 1. Kernel bound
K_n(z) = ∫₀^∞ e^{−z cosh t} cosh(nt) dt for Re z > 0. Hence |K_n(κs)| ≤ K_n(a s) for s > 0, and K_n(as) ≤ C_n (as)^{−1/2} e^{−as} for s ≥ 1.

## 2. Lemma. For some C and m (depending on g, k, Ω, R): |φ|, |φ₁|, |φ₂| ≤ C(1+r)^m e^{−a r} on r ≥ R+3.
Proof. Take a cutoff χ(r) with χ = 0 for r ≤ R+1 and χ = 1 for r ≥ R+2. u = χφ ∈ H¹(ℝ²) solves (Δ−κ²)u = h, where
  h = 2∇χ·∇φ + φΔχ = div(2φ∇χ) − φΔχ,
and h is supported in the annulus R+1 ≤ r ≤ R+2. The symbol |ξ|²+κ² never vanishes (its real part is ≥ A > 0), so u is the unique L² solution: u = −(2π)^{−1}K₀(κ|·|) * h. Integrate the divergence term by parts onto the kernel, and use K₀′ = −K₁ and §1. For r ≥ R+3 this gives |u(x)| ≤ C‖φ‖_{L¹(annulus)} (K₀+K₁)(a(r−R−2)) ≤ C e^{−ar}, since e^{a(R+2)} is absorbed into C.
For φ₁: u₁ = χφ₁ has source h₁ (annulus part, as above) plus (ik/ν)χφ. The annulus part is ≤ Ce^{−ar}. The volume part is bounded by
  (k/2πν)∫K₀(a|x−y|) |χφ(y)| dy ≤ C∫ (1+|x−y|^{-1/2}·1_{|x−y|≥1} + |log|x−y||·1_{|x−y|<1}) e^{−a|x−y|}(1+|y|)^m e^{−a|y|} dy.
Then e^{−a(|x−y|+|y|)} = e^{−a|x|}e^{−a t(y)} with t = |x−y|+|y|−|x| ≥ 0. The level set {t < τ} is an ellipse with foci 0 and x, and its area is ≤ π(r+τ)√(τ(r+τ)). So ∫e^{−at}(poly) dy ≤ C(1+r)^{m+2}. This gives the same form with m → m+2. For φ₂ repeat the step with source (2ik/ν)φ₁. ∎
(The log-singular piece near y = x is integrable, and it is bounded by sup over B₁(x) of the integrand. The same polynomial bound holds.)

## 3. Theorem. For k ≠ 0 and Ω ≠ 0, ω_k[g], w₁ and w₂ tend to 0 uniformly as r → ∞.
|w_j| = e^{x₁/2ν}|φ_j| ≤ e^{r/2ν}C(1+r)^m e^{−ar} = C(1+r)^m e^{−βr} → 0, with β > 0. For ω alone there is a simpler route that also covers Ω = 0. By Kato, Δ|φ| ≥ A|φ|, and |φ| → 0 by the sub-mean-value property plus φ ∈ L². MP against ‖g‖_∞K₀(r/2ν)/K₀(R/2ν) then gives |ω| ≤ C‖g‖_∞ r^{−1/2}e^{−(r−x₁)/2ν} → 0. ∎

So the MP step of ASM_DTNOM §1 applies as stated: U = |ω| or U = |w₁| is a subsolution tending to 0. For V ≥ 0, lim sup(U−V) ≤ 0 at ∞, so the annulus MP with ρ₀ → ∞ is valid.

## 4. Caveats (honest)
- **Ω ≠ 0 is required for w₁ and w₂.** At Ω = 0, a = 1/2ν, and the proof gives only (1+r)^m on the downstream axis. The Kato-level barrier r·K₁(ar) (exact: (Δ−a²)(rK₁(ar)) = −2aK₀(ar)) grows like r^{1/2} there. ASM_DTNOM's phrase "every real Ω" should read "every real Ω ≠ 0". This does not matter for the NK ball.
- The constants C, m in §2 are qualitative. MP only needs the limit, not a rate, so this is sufficient. None of the ASM_DTNOM numbers (C′ = 5.95e3/1.17e4) depend on them.
- The inputs are standard: Lax–Milgram, the integral representation of K_n, and the L² uniqueness of the free-space (Δ−κ²) problem. Verified by hand; not machine-checked.
