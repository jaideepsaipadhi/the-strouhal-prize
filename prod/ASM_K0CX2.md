# ASM_K0CX2 — explicit counterexample: k=0 velocity is unbounded on capped Ŵ_h² flux data (asm_k0cx2_, round 1, awaiting referee)
Pure math. The only computation was a <1 s evaluation of three closed-form constants. No MORNING_RUNS entry.
This closes rigor gaps (a), (b), (c) of the REJECTED asm-k0-capped-cex (ASSEMBLY_LOG) and makes ASM_K0G §2 a proof.

## 0. Setting (exact definitions used)
- Weight (ASM_WNORM, ASM_NORM_RB): Ŵ_h(y)² = (1+r)(1+s_h(t)), with r = |y|, t = r − y₁ ≥ 0, s_h(t) = h·tanh(t/h), h = 1.
- Kernel (ASM_N57V §1, accepted): u₀ = H*g, with H = J·Hess Ψ (J the rotation by ±π/2; the sign convention is irrelevant below), and
  Hess Ψ = M(∇E) + νM(∇Φ) + diag(0,Φ), M(p,q) = [[p,q],[q,−p]], ∇E(z) = z/(2π|z|²).
  Remainder bound (accepted): |H(z) − P(z)| ≤ A e^{−a d(z)/2}/|z| + B e^{−a d(z)}/√|z|, where P := J·M(∇E), A = 0.7278, B = 1.4105, a = 12.5, d(z) = |z| − z₁.
- Y0 row: inf{sup Ŵ_h²|G| : g₀ = ∇·G}. Here g denotes the flux G itself, so its Y0 norm is ≤ sup Ŵ_h²|g|.

## 1. (a) Exact upstream weight, cap included [PROVED]
For y₁ ≤ 0: t = r − y₁ ≥ r, and s_h ≤ h everywhere, so Ŵ_h(y)² ≤ (1+r)(1+h) = 2(1+r).
Define f(y) := Ŵ_h(y)⁻². Then f(y) ≥ 1/(2(1+r)) on {y₁ ≤ 0}: decay 1/r, not 1/r².
Contrast (uncapped): W² = (1+r)(1+t) ≥ (1+r)² there, so f ≤ (1+r)⁻², and the integral in §3 converges. The cap is the cause.

## 2. (b) Sign-fixed kernel row on a sector [PROVED]
Write z = |z|(cos θ, sin θ). Then M(∇E)(z) = (2π|z|)⁻¹[[cos θ, sin θ],[sin θ, −cos θ]], and applying J gives P(z) = ±(2π|z|)⁻¹[[−sin θ, cos θ],[cos θ, sin θ]].
Hence P(z)e₂ = ±(2π|z|)⁻¹(cos θ, sin θ). On the sector Θ = {π/4 ≤ θ ≤ π/2}, the first component has the FIXED sign ± and modulus cos θ/(2π|z|) ≥ 0.
Because P is odd (P(−z) = −P(z)), the choice z = x − y or z = y − x only flips the global sign. It stays fixed on the sector.
On Θ, d(z) = |z|(1 − cos θ) ≥ κ|z|, κ = 1 − 1/√2 = 0.2929. So the Φ-parts are exponentially small there (the data are outside the kernel's wake paraboloid).

## 3. The counterexample [PROVED]
Evaluation point x = 0. Data sector (upstream): S = {y = −z : z ∈ Θ} = {arg y ∈ [5π/4, 3π/2]}, so y₁ ≤ 0 on S. Fix R ≥ 0 and N > R.
  g_N(y) := Ŵ_h(y)⁻² · 1_S(y) · 1_{R ≤ |y| ≤ N} · e₂.
- (c) Measurability and bound: g_N is a continuous function times an indicator of a closed set, so it is measurable. sup Ŵ_h²|g_N| = 1 exactly, since Ŵ_h ≥ 1 is finite. g_N is bounded (|g_N| ≤ 1), compactly supported, and vanishes on |y| < R. So it is admissible for the exterior problem when R ≥ 1: nothing sits near the body unless R is chosen small, and even at R = 0 the integrand is locally integrable (|P| ~ 1/|z|).
- Main term: ±e₁·∫P(−y)g_N(y)dy = ∫_R^N∫_{π/4}^{π/2} [cos θ/(2πr)]·f·r dθ dr ≥ ∫_{π/4}^{π/2}cos θ dθ ·(1/(2π))·∫_R^N dr/(2(1+r))
  = c₀·ln((1+N)/(1+R)), with c₀ = (1 − 1/√2)/(4π) = 0.023308.
  The integrand has one sign, so nothing cancels.
- Remainder: using f ≤ 1, the sector width π/4 and d ≥ κr,
  |∫(H−P)(−y)g_N dy| ≤ (π/4)∫_0^∞[A e^{−aκr/2} + B√r e^{−aκr}]dr = (π/4)[2A/(aκ) + BΓ(3/2)/(aκ)^{3/2}] = 0.4524,
  uniformly in R and N (aκ = 3.6612).
- Therefore |u₀[g_N](0)| ≥ 0.023308·ln((1+N)/(1+R)) − 0.4524 → ∞ as N → ∞, while sup Ŵ_h²|g_N| = 1.
- Limit g_∞ (N = ∞): the remainder part is absolutely integrable, and the P-part of the e₁-component is a non-negative integrand with integral +∞. So the defining integral of u₀(0) diverges to ±∞: |u₀(0)| = ∞. ∎
- Threshold example: the bound exceeds 1 once (1+N)/(1+R) > e^{62.3}. The divergence is real but extremely slow, consistent with ASM_K0CAP §2.

## 4. Consequences and scope
- PROVED: no C with sup|∇ψ₀| ≤ C·sup Ŵ_h²|G|, for any R. It also fails for any output weight ≥ 1. This confirms ASM_K0G §2 and repair R1 (uncapped W² on the k=0 flux row) of ASM_N57B, ASM_K0CAP §4, and ASM_RBWA.
- Representation independence: u₀ depends on g only through ∇·g (ASM_NORM_RB §5(iii)(b)). Any other representation G' of ∇·g_N gives the same u₀, and inf sup Ŵ_h²|G'| ≤ 1. So the Y0 inf norm does not rescue the bound.
- Caveats: (i) this is the whole-plane kernel. The cylinder correction is not treated, as in K0O/K0F/K0G, but the data sit at |y| ≥ R far from the body and the divergence comes from r → ∞. (ii) The point x = 0 was the one the item asked for. For a general fixed x the same argument works with r ≥ 2|x|, but the constants were not derived.

## Status
- VERIFIED (by hand; the constants c₀ = 0.023308, aκ = 3.6612 and the remainder 0.4524 were evaluated in <1 s): §§1–3.
- ESTIMATED: none.
- OPEN: the cylinder-corrected version; constants for a general x.
