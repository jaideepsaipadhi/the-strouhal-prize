# mid_n57_LEAF — rewrite of ASM_THEOREM §9.2 leaf N5.7 with zero-order target   [mid-divcert-n57, round 1, awaiting referee]
Pure math. Nothing was run beyond arithmetic. No MORNING_RUNS entry: the user directs that computation is handed over only when we are absolutely sure, with referee agreement, that the small computation closes the gap. No small computation closes this gap.
Notation as in ASM_N57, ASM_N57B and ASM_N57V: ν = 1/25, a = 12.5, L₀ = ∂₁ − νΔ, W² = (1+r)(1+s) with s = r − x₁, G = sup W²|g|, K(z) = e^{−ad(z)/2}/|z|, and C_I := C_I[W,W²] ≤ 176 (N57B §3, PROVED).
Scope: the reference operator is the whole-plane free-stream Oseen operator, as in N57 §§1–2. The cylinder and the mean-flow block are not treated here (see §5).

## 1. Rewritten leaf (replaces the §9.2 "New N5.7" line)
**N5.7z.** Take data f = ∇·g + D·m, where m is the fixed mass profile of N57 §2. Let ω₀ = L₀⁻¹f, ψ₀ = (−Δ)⁻¹ω₀ and u₀ = ∇^⊥ψ₀. Output (e, a₀) ⊕ ℝ(D), with e = sup W|ω₀| and a₀ = sup W|u₀|.
- (z-i) e ≤ E_g·G + E_m·|D|.
- (z-ii) a₀ ≤ U_g·[G + moment seminorms of §4] + U_m·|D|.
- b₀ = sup W²|∇ω₀| is removed from the target. It is FALSE as a target (N57 §3; MID_DIVCERT Lemma 4.1, referee-accepted). It is not needed in X′ (MID_NOB).

## 2. (z-i) with explicit constants [PROVED, by assembling accepted pieces]
- E_g ≤ C_Φ·C_I ≤ 18.19·176 = 3.21e3. The inputs are N57 §1 (C_Φ, referee-VERIFIED) and N57B §3 (C_I ≤ 176).
- E_m ≤ 8.06 (ASM_THM_EBLOCK, PROVED).
- This supersedes the INDICATIVE "96·G" of N57 §2 as the proof constant. 96 remains the realistic size (INDICATIVE). The hand bound is about 33× loose.
- Validity condition: g must be measured in the UNCAPPED W² (repair R1 of N57B). With capped Ŵ², (z-i) is FALSE (N57B §1, log L).

## 3. (z-ii): the part of the velocity that is controlled [PROVED, new]
Start from the exact kernel of N57V §1. Hess Ψ = M(∇E) + νM(∇Φ) + diag(0, Φ), and u_i = −(∇^⊥)_i ∂_jΨ * g_j.

**Lemma 3.1 (block structure).**
- Written out: u₁ = ∂₂∂₁Ψ*g₁ + ∂₂∂₂Ψ*g₂ and u₂ = −∂₁∂₁Ψ*g₁ − ∂₁∂₂Ψ*g₂.
- The Hessian entries are ∂₁∂₁Ψ = ∂₁E + ν∂₁Φ, ∂₁∂₂Ψ = ∂₂E + ν∂₂Φ and ∂₂∂₂Ψ = −∂₁E − ν∂₁Φ + Φ.
- Hence **Φ enters only in u₁, and only through g₂.** In particular u₂ contains no Φ-block, and g₁ never meets Φ.
- Proof: read off the identity. ∎

**Lemma 3.2 (∇Φ-part).** Write u = u^E + u^{∇Φ} + u^Φ following the three terms. Then
  sup W|u^{∇Φ}| ≤ 0.7278·C_I·G ≤ 128.1·G.
- Proof: |νM(∇Φ)|_op = ν|∇Φ| ≤ νC_Φ K = 0.7278·K (N57 §1). This is the same kernel K for which C_I ≤ 176 was proved. ∎

So the whole obstruction of N57V sits in u^E (the potential part, kernel 1/(2π|z|)) and in u^Φ = Φ*g₂ (into u₁).

## 4. Symmetry and gauge: what the moment seminorms must be [PROVED]
**Lemma 4.1 (Fix(S) parity of the k = 0 flux).**
- Assume x ∈ Fix(S), with S = (y₂ → −y₂) ∘ (t → t + T/2).
- Then ω_j(y₁,−y₂) = −(−1)^j ω_j, u_{j,1}(·,−y₂) = (−1)^j u_{j,1} and u_{j,2}(·,−y₂) = −(−1)^j u_{j,2}.
- Hence every k = 0 flux term ω_{−j}u_j (and likewise the Oseen and residual fluxes, which are built the same way) has **g₁ odd and g₂ even in y₂**.
- Consequences:
  - m₁(y₁) := ∫g₁ dy₂ ≡ 0. The g₁-part of the net flux vanishes, which kills obstructions N57V §2(b) and (c) for g₁.
  - m₂ is NOT zero by parity. **Correction to N57V §3:** there, "g₂ odd, m₂ ≈ 0" is wrong; g₂ is even.
- Proof: the parities multiply. ∎

**Lemma 4.2 (gauge).**
- The velocity depends only on f = ∇·g. Adding ∇^⊥χ to g changes neither f nor u.
- Suppose M₂(y₁) := −∫_{y₁}^∞ m₂ exists with |M₂| ≤ μ₂(1+|y₁|)^{−1/2} for y₁ > 0. Take χ = M₂(y₁)·ℓ^{−1}η₀(y₂/ℓ), with ℓ = √(1+|y₁|) and η₀ even, ∫η₀ = 1. Then g′ = g + ∇^⊥χ has m₂′ ≡ 0.
- The change is small: |∇^⊥χ| ≤ C_η μ₂(1+|y₁|)^{−3/2} on |y₂| ≲ ℓ, which is ≤ C′μ₂W⁻², so G′ ≤ G + C′μ₂.
- Parities are preserved: g₁′ stays odd and g₂′ stays even.
- Proof: ∂₁χ integrates in y₂ to M₂′ = m₂. For the size, ∂₂χ ~ M₂ℓ^{−2} and ∂₁χ ~ m₂ + M₂ℓ^{−2}. On the support, W² ≤ C(1+|y₁|). ∎
- So the invariant moment seminorm that V-a (N57V §4) must carry is μ₂ = sup (1+|y₁|)^{1/2}|M₂(y₁)|, a tail of m₂. The pointwise (1+|y₁|)^{3/2}|m₂| is sufficient for it, but not necessary.

## 5. NEGATIVE: moments on top of W⁻² data are NOT enough [heat-model level, same standard as N57 §3 and N57V §2; rates INDICATIVE]
Assume g₂ even, with m₂ ≡ 0 after the gauge of Lemma 4.2 and |g₂| ≤ GW⁻². At x = (L, 0), u^Φ₁ = ∫₀^L ds ∫(G_{L−s}(y₂) − G_{L−s}(0)) g₂(s, y₂) dy₂, where the second term vanishes because m₂ = 0.
- Slices with s < L/2 contribute ~ L^{−3/2}·∫_{√s}^{√L} dy ~ L^{−1} each. Integrating over s gives u₁ = O(1), so W|u₁| ~ √L.
- The obstruction is the unbounded second moment of W⁻²-data at |y₂| ≫ √s, where W⁻² ~ y₂⁻².
- With |g₂| ≤ G₃W⁻³ and m₂ ≡ 0, the same computation gives ∫₀^{L/2} L^{−3/2}log(L/s) ds ~ L^{−1/2}, so W|u₁| = O(1).
- With |g₂| ≤ G₃W⁻³ and m₂ ≠ 0, the result is W|u₁| ~ log L.

**Conclusion.** The zero-order target a₀ = sup W|∇ψ₀| can hold only with an anisotropic data norm. Proposed Y₀:
  G₁ = sup W²|g₁| (g₁ odd), G₂ = sup W³|g₂| (g₂ even), and μ₂ as in Lemma 4.2.
- Is this compatible with Lip? The k = 0 bilinear fluxes are ω u₂ in the g₂ slot. This needs X to carry sup W²|u₂,₀| (the mean-flow rate u₂ ~ x⁻¹). u₂ has no Φ-block (Lemma 3.1), but its ∇Φ- and E-parts at weight W² are NOT covered by C_I[W,W²]. That would need C_I[W²,·] with the ∂₁-gain of ∂₁Φ.
- This is the same log-borderline as mid_k0x (the full-U₀ inverse is conjectured to be log-unbounded).

## Status
| piece | status |
|---|---|
| N5.7z statement (e, a₀) ⊕ ℝ(D); b₀ removed | WRITTEN (design) |
| (z-i) e ≤ 3.21e3·G + 8.06·\|D\| (uncapped W² data) | PROVED (assembled from N57 §1, N57B §3, EBLOCK) |
| Lemma 3.1: Φ enters only u₁ via g₂ | PROVED |
| Lemma 3.2: W\|u^{∇Φ}\| ≤ 128.1·G | PROVED (new) |
| Lemma 4.1: Fix(S) gives g₁ odd, g₂ even, m₁ ≡ 0; corrects N57V §3 | PROVED (new) |
| Lemma 4.2: m₂ removable by gauge; invariant seminorm μ₂ | PROVED (new) |
| (z-ii) a₀ from div(W⁻²) data, even with moments | FALSE at heat-model level (§5; rate INDICATIVE) |
| (z-ii) with G₁ ⊕ G₂(W³) ⊕ μ₂: the u^E and u^Φ constants | MISSING (heat-model says O(1)) |
| X needs W²\|u₂,₀\| for Lip compatibility; the matching inverse bound | MISSING (log-borderline, cf. mid_k0x) |
| cylinder and mean-flow block | not treated (N57 §5, mid_k0x) |
