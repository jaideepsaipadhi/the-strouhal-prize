# 392 — Unified X/Y norms for the Re = 50 layout and the quadratic (Z₂) estimate: two of three blocks PROVED, one REDUCED

Status: 2026-11-18. Self-refereed (§5). Item 1 of the pre-compute list.

## 0. Layout and norm table
Unknown h = (h_k)_k (velocity harmonics), plus δΩ and the border scalars. Classes: k = 0 | core 0 < |k| < k_c | tail |k| ≥ k_c (k_c ≈ 50; 389).

| class | X (solution) | Y (data) | inverse used |
|---|---|---|---|
| k = 0 | group-A / hybrid k=0 norm (187/188; unchanged) | group-A flux norm | group A + 105 core |
| core | 105 core norm (graph norm, weighted sup + gradient; ASM §8.2–8.4) | Y_c ⊕ Y_e (105, incl. local-L² slots) | certified C (388 S_B) + 105 exterior |
| **tail** | **X_t := ‖∂_t h‖ + ‖νAh‖ + ‖h‖ + ‖∇h‖ in L²(𝒟×𝕋)** (A = Stokes operator, no-slip) | **Y_t := L²(𝒟×𝕋)** (Leray-projected) | T′/389 + maximal regularity |

δΩ ∂_t h needs ‖∂_t h‖_{Y_t} ≤ ‖h‖_{X_t}. This is built in, so the tail needs no (1+|k|) weight (compare 383 Prop. B: the weight now sits inside X_t).

## 1. Lemma 392.1 (tail inverse into X_t) — PROVED
For k ≠ 0, A is self-adjoint and ≥ 0 on L²_σ(𝒟). Per harmonic, (ikΩ + νA)⁻¹ satisfies
  ‖ikΩ(ikΩ+νA)⁻¹‖ ≤ 1,  ‖νA(ikΩ+νA)⁻¹‖ ≤ 1,  ‖(νA)^{1/2}(ikΩ+νA)⁻¹‖ ≤ (2|k|Ω)^{−1/2}
(spectral theorem: sup_{λ≥0} of |kΩ|, λ and √λ over |ikΩ + λ|). Writing the tail equation as (∂_t + νA)h = Pf − P[U·∇h + h·∇U] =: g gives
  ‖∂_t h‖ + ‖νAh‖ ≤ 2‖g‖ ≤ 2(‖f‖ + C_U‖∇h‖ + G‖h‖),
with ‖h‖, ‖∇h‖ from Lemma T′ (387; 04's surjectivity). So **τ_X := ‖T‖_{Y_t→X_t} is explicit**: τ_X ≤ (1 + 2·1 + …)-type closed form in τ, τ_∇, C_U, G. ∎

## 2. Lemma 392.2 (tail × tail → tail, core × tail → tail) — PROVED modulo one 1-D constant
(a) Tail × tail. ‖P[(h·∇)g]‖_{L²(𝒟×𝕋)} ≤ ‖h‖_{L^∞_t L⁴_x} ‖∇g‖_{L²_t L⁴_x}.
- Ladyzhenskaya on H¹₀(𝒟) (zero extension): ‖h_k‖²_{L⁴} ≤ √2‖h_k‖‖∇h_k‖. And ‖∇h_k‖² = ⟨Ah_k, h_k⟩ ≤ ‖Ah_k‖‖h_k‖. With a_k = kΩ‖h_k‖ and b_k = ν‖Ah_k‖ (both ℓ²-summable
  by ‖h‖_{X_t}):
  Σ_k ‖h_k‖_{L⁴} ≤ 2^{1/4} Σ_k (kΩ)^{−3/4} ν^{−1/4} a_k^{3/4} b_k^{1/4} ≤ 2^{1/4} ν^{−1/4} (Σ_{|k|≥k_c}(|k|Ω)^{−3/2})^{1/2} ‖h‖_{X_t}.
  **The k-sum converges** (exponent 3/2). At k_c = 50, Ω = 0.3825: Σ ≈ 2·2(k_cΩ)^{−1/2}/Ω ≈ 2.4, so the factor is ≈ 2^{1/4}·0.04^{−1/4}·1.55 ≈ 4.1.
- ‖∇g_k‖²_{L⁴(r>1)} ≤ √2‖∇g_k‖‖∇²g_k‖ (inversion-reflection extension, 197), and ‖∇²g_k‖ ≤ C_S(‖Ag_k‖ + ‖∇g_k‖) (**Stokes regularity on the
  exterior of the unit disk**).
⇒ Z₂ tail block ≤ 4.1 · 2^{1/4} · √(C_S/ν) (scale) · ‖h‖‖g‖: finite and explicit once C_S is known.

**C_S is a 1-D computation.** The domain is separable (angular Fourier m, radial Bessel K_m), so the Stokes resolvent is explicit per (m, k), and C_S is a sup
over m of closed-form ratios, certifiable in arb. (This also closes the ledger's old "B4 near-wall regularity" leaf for the tail.)

(b) Core × tail → tail. ‖(h_c·∇)g_t‖ ≤ sup|h_c|‖∇g_t‖ and ‖(g_t·∇)h_c‖ ≤ sup|∇h_c|‖g_t‖. The core X norm controls sup|h_c| and sup|∇h_c|. ✓ (Constants are the
existing core Lipschitz rows.)

## 3. Tail → core rows and k = 0 rows — REDUCED (the one real blocker)
Tail × tail and tail × core products land in **core** harmonics (|k| < k_c, including k = 0) as L²-in-space data. The core data spaces are pointwise-weighted:
105's Y_e flux slot is sup W|F| in the exterior, and group A's k = 0 flux norm has wake weights up to W⁻³⁻⁴. An L²-only tail cannot feed them.
- **Interior (r ≤ 100): fine.** 105's Y_c is velocity-H⁻¹ on D₂ with local L² slots, and L² data embed. ✓
- **Exterior (r > 100), core k ≠ 0 and k = 0: BLOCKED as posed.** This needs a **weighted** tail norm. Power weights (1+r)^s with s < 1 are A₂, so Lemma T′
  extends (the pressure term is handled by weighted Riesz bounds; the exact Mellin norms of 188 are the tool). But the k = 0 flux slot needs F = h⊗h ≲ W⁻³⁻⁴,
  i.e. tail decay ~ r^{−2}, i.e. **s ≥ 2, outside A₂.**
- **Route:** split the tail velocity in the exterior into a potential multipole part (explicit, ~ r^{−1−|m|}, handled as 105's ψ-cut / 174-A do) plus a
  remainder in an A₂ weight (s < 1). The quadratic terms then pair (multipole)⊗(multipole) explicitly, and the rest has an extra r^{−s} from each factor.
  Not yet written.
- **Why the size is harmless.** These terms are quadratic in the NK ball radius (r ~ 1e-7), so any finite constant up to ~10³–10⁴ fits the 364-type budget
  (to be re-derived, item 2). Only **finiteness with a moderate explicit constant** is needed, not sharpness.

## 4. What item 1 now needs
1. C_S (1-D Bessel/arb, cheap): completes §2.
2. The weighted tail lemma T′_s (s < 1) plus the multipole split in the exterior: completes §3. This is a few pages of mathematics, the hardest of the pre-compute items.
3. Then Lip(DF) / Z₂ assembled across the three classes. The k = 0 × core and core × core blocks are unchanged from the existing pipeline.

## 5. Self-referee
- 392.1: spectral bounds exact. ✓ P is an L² contraction. ✓ "2‖g‖" adds the two max-reg bounds. ✓ Uses T′ for ‖h‖ and ‖∇h‖; consistent. ✓
- 392.2(a): Ladyzhenskaya with √2 holds for H¹₀ on any planar domain (zero extension). ✓ ‖∇h‖² = ⟨Ah, h⟩ needs h ∈ D(A) (Leray, no-slip). ✓
  The ℓ¹-in-k sum: CS with weights (kΩ)^{−3/2} and Young's a^{3/4}b^{1/4} ≤ ¾a + ¼b (applied after CS on the squares: ≤ (Σ a^{3/2}b^{1/2})^{1/2} ≤ ‖·‖ by
  Hölder ℓ^{4/3}×ℓ⁴ → ℓ²·ℓ²). ✓ The numeric 4.1 is IND (sum approximated by an integral; the exact sum is computable).
  ∇g ∉ H¹₀, so the extension constant of 197 is needed. ✓ C_S is genuinely open; exterior-disk Stokes regularity constants are not in the repo.
- §3: the A₂ threshold is correct (power weights |x|^{2s} ∈ A₂(ℝ²) iff −1 < s < 1). The diagnosis that the k = 0 flux slot needs s ≥ 2 follows from 188's
  weights (W⁻³ data). The multipole route is plausible and in the spirit of the existing 105/174 machinery, but unwritten.
- Verdict: **ACCEPT (392.1 PROVED; 392.2 PROVED modulo C_S; §3 REDUCED).**
