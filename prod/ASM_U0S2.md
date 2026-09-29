# ASM_U0S2: slice-mean split of u₀ and the j=0,k=0 flux ω₀∇^⊥ψ₀ (asm_u0s2_, round 1, awaiting referee)
This is pure math. Nothing was run. There is no MORNING_RUNS entry.
Notation follows N57V and RBWB: a = 12.5, W² = (1+r)(1+s), s = d(x) = |x|−x₁, and Fix(S) is the reflection x₂ → −x₂. Under Fix(S), ω₀ is odd, u₁ is even and u₂ is odd. Y₀ = inf sup W²|G| over G with g₀ = ∇·G. u = ∇^⊥ψ₀.
Starting point: RBWB §4 proved that the j=0 monomial is short by a full r^{1/2}, because u₀ does not decay in the wake while Ŵ = W there.

## 1. The Φ-block is streamwise and even [PROVED, exact algebra from N57V §1]
- N57V gives Hess Ψ = M(∂E) + νM(∂Φ) + diag(0, Φ) and u = −∇^⊥∂ⱼΨ * gⱼ.
- The only non-decaying entry is the Φ entry ∂₂₂Ψ. It enters only through ∂₂ in ∇^⊥, and ∇^⊥ puts ∂₂ into the first component. So the Φ-block is u_B = ±(Φ * g₂, 0). It is STREAMWISE. (N57V §2(a) calls this component "u₂". That label is a transcription slip; the scaling argument there is unaffected.)
- u₂ has no Φ entry: its kernel is ∂₁₁Ψ, ∂₁₂Ψ = ∂ⱼE + ν∂ⱼΦ.
- Fix(S) forces g₂ to be even in y₂ (∂₂g₂ must be odd), and Φ is even in z₂. Hence u_B is even, which is consistent with u₁.
- Correction to N57V §3: physical forcing has g₂ = ω u₂, which is EVEN, not odd. Its slice mean m₂ is generically nonzero. What saves the argument is the parity of the PRODUCT: the non-decaying flux piece ω₀u_B is odd, and it sits in the G₁ slot.

## 2. Exact flux identity (Lamb form) [PROVED, pointwise, for any domain]
In 2D with ∇·u = 0 we have u·∇u = ∇(|u|²/2) + ω u^⊥. Hence
  ω u = −(u·∇u)^⊥ + ∇^⊥(|u|²/2),   so   ∇·(ω u) = ∇·[−(u·∇u)^⊥].
Polarised version for the Lipschitz row, with u, v divergence-free:
  ∇·(ω_u v + ω_v u) = ∇·[−(u·∇v + v·∇u)^⊥].
So G′ = −(u·∇u)^⊥ is an admissible Y₀ representative of the j=0 flux, and |G′| = |u·∇u|.
Caveat: if Y₀ on {r ≥ R} is tested against φ that does not vanish on Γ_R, the dropped ∇^⊥q adds ∮φ∂_τq. That term vanishes only for φ constant on Γ_R, so the weak form must be checked; see open item 3.

## 3. Split and weighted Lipschitz bound [PROVED given the seminorms; the constant is explicit and R-independent]
Add the following k=0 velocity seminorms to X, on the exterior E = {r ≥ R}:
  A₁ = sup|u₁|          (slice-mean Φ-block; no decay required)
  A₂ = sup (1+r)^{1/2}|u₂|  (remainder, weighted)
  D₁ = sup W²|∂₁u|,   D₂ = sup W²(1+r)^{−1/2}|∂₂u|.
Since W²|u·∇v| ≤ |u₁|W²|∂₁v| + (1+r)^{1/2}|u₂|·W²(1+r)^{−1/2}|∂₂v|, we get
  sup W²|u·∇v| ≤ A₁(u)D₁(v) + A₂(u)D₂(v) ≤ 2‖u‖‖v‖   (max-norm on (A₁, A₂, D₁, D₂)).
**j=0,k=0 Lip coefficient ≤ 4** for the symmetrised pair, the same at R = 50 and R = 200. There is no ν or R dependence, because this is a pure product estimate.
- The full r^{1/2} gap of RBWB is removed ALGEBRAICALLY. The non-decaying u₁ now multiplies only ∂₁v. In the wake ∂₁v is the slow direction, and it is ∂₁u₁ = −∂₂u₂, not ω.
- The ω₀-weight no longer enters the j=0 row at all.
Alternative route (also exact, same conclusion): the odd flux F = ω₀u_B e₁ admits the gauge (0, ∂₁H), with H = ∫_{−∞}^{x₂}F, because ∫F dx₂ = 0 by oddness. On slices with x₁ ≥ R we get sup W²|∂₁H| ≤ 7.83·K whenever |∂₁F| ≤ K(1+r)^{−3/2}(1+s)^{−2}.
- Proof of the constant: for |t| ≥ |x₂| we have r_t ≥ r and s_t ≥ s, which pulls out W⁻²(x). The remaining factor is ∫(1+r_t)^{−1/2}(1+s_t)^{−1}dt.
  - For t ≤ x₁: s_t ≥ t²/(2^{5/4}√x₁), which gives (π/2)2^{5/8} = 2.431.
  - For t ≥ x₁: s_t ≥ (√2−1)t, which gives ≤ 5.40.
  - Total 7.83.
- This route needs streamwise regularity of ω₀, which is less natural than §3's D₁. It is recorded but not preferred.

## 4. Deliverability of the new seminorms (A: Y₀ → X) [ESTIMATED, not proved]
Scale analysis uses N57V's kernel bound together with Fix(S) symmetrisation of the data:
- A₁: the 1/|z| kernel against W⁻² data gives ~ r^{−1/2}log r in the wake, and Φ*W⁻² is bounded (N57V indicative: 4.06). So A₁ is plausibly finite. No constant yet.
- A₂: the u₂ kernels are ∂ⱼE and ν∂ⱼΦ, with no Φ block.
  - The ν∂Φ part is ≤ 0.7278·C_I·G/W ≤ 0.7278·C_I·G/(1+r)^{1/2}. This is PROVED given the accepted C_I ≤ 140.
  - The ∂E part: the crude |z|⁻¹ bound loses a log in the wake. Using Fix(S) symmetrisation, the odd/even pairing of ∂₂E with even g₂, and of ∂₁E with odd g₁, gains z₂/z₁ and removes the log, giving ~ r^{−1/2}. Upstream (N57V (b)) and lateral (N57V (c)) give L^{−1/2}. So the weight (1+r)^{1/2} is exactly right. ESTIMATED; a rigorous region-by-region constant is MISSING.
- D₂: in the wake ∂₂u₁ ~ ∂₂Φ*g₂ ~ W⁻¹ = r^{−1/2}, so √r|∂₂u| = O(1). ESTIMATED.
- D₁ is the residual gap. ∂₁u₁ contains ∂₁Φ*g₂. |∂₁Φ| ~ ρ^{−3/2} has slice mass ~ ρ^{−1}, so data aligned against sign(∂₁Φ(x−·)) gives ∂₁u₁(x) ~ (log r)/r = W⁻²·log r. The cancellation ∫∂₁Φ dz₂ = 0 does not stop a pointwise-aligned adversarial g. Hence the expected truth is D₁ = ∞ but D₁^L := sup W²(1+ℓ)⁻¹|∂₁u| < ∞. The j=0 row is then short by (1+ℓ) × A₁ = O(1), which is ONE LOGARITHM.
- All D-seminorms need a Calderón–Zygmund step: ∂u is order 0 in G. So they require the C^α_W part of Y₀. This is available in the norm, but no constant has been derived.

## 5. Verdict
- PROVED: the non-decaying Φ-block of u₀ is streamwise and even (§1), which corrects N57V's labels and its m₂ remark.
- PROVED: the exact Lamb re-gauge ∇·(ωu) = ∇·[−(u·∇u)^⊥] (§2). It gives the j=0,k=0 Lip coefficient ≤ 4 at R = 50 and R = 200 in the seminorms (A₁, A₂, D₁, D₂). The gauge lemma constant is 7.83.
- ESTIMATED: A₁, A₂, D₂ are deliverable. D₁ is off by exactly log r. So the j=0 gap is reduced from r^{1/2} (RBWB) to ln r.
- NOT achieved: an explicit rigorous constant for the remainder bound sup(1+r)^{1/2}|u₂| ≤ C·G. Only its ν∂Φ half is proved (≤ 0.7278·C_I). The ∂E half is MISSING.
Open items:
1. A rigorous constant for A₂'s ∂E half, done region by region with Fix(S) pairing.
2. Kill the last log. Options are a log-weakened (D₁^L, A₁) pair together with a proof that u₁ gains 1/(1+ℓ) somewhere, or moment (V-a) data.
3. Check that the ∇^⊥q boundary term on Γ_R matches the Y₀ weak form.
4. The C^α constants behind D₁ and D₂.
