# 133 — Item 1, k ≥ 1, alternative route: an all-L² (Hilbert, per-k) exterior. Audit

2026-09-28, round v27. Owned: this doc, `scripts/el2_symbols.py` (→ `.log/.json`, ~4 min) and `scripts/el2_bridge.py` (→ `.log`, ~1 min). No other file was edited. Numbers are **float, IND**, unless marked PROVED.

Hypothesis tested: move the exterior at k ≥ 1 to an L²-type space, where 113's reference B works (‖K‖_{L²} = 0.80 at R₁ = 100), and rebuild the other exterior ingredients there. The k = 0 exterior stays in 12/07's weighted sup, because 124 and its referee show that L² is impossible at k = 0 (Oseenlet not in L², reference inverse unbounded).

Constants: ν = 2/65, Ω̄ = 0.436271, s(ξ) := i(kΩ̄ + ξ₁) + ν|ξ|² (Oseen-about-e₁ symbol; the Leray part has norm 1 on div-free fields). ‖u‖_{H¹_β}² := β²‖u‖² + ‖∇u‖².

## 0. Verdict

**NO. The *unweighted* all-L² exterior at k ≥ 1 does not close the NK structure.** The failure is structural, not a matter of constants:

- The k = 0 row stays in sup W with weight W² on the flux.
- That row receives the Reynolds stress Σ_j v_j⊗v_{−j} (bilinear, a Z₂ row) and the linear x̄-coupling v̄_j⊗v_{−j} (a Z₀ row).
- **No bound sup W|u₀| ≤ C‖v_j‖‖v_{−j}‖ holds for any unweighted Sobolev norm on the harmonics** (§2.5, counterexample: the bound grows like W(x₀)).
- 124 rules out moving k = 0 to L². So the interface between the L² harmonics and the sup-W mean flow cannot be written.

**What does survive (with gains over 12/83):**
1. The per-k inverse is bounded with explicit symbol constants.
2. The k ≠ 0 algebra closes with a small coefficient.
3. Ring coupling needs only H¹, not H², and the pressure term becomes exact via Riesz transforms.
4. Circulation is automatic.
5. Plain-Oseen wake Neumann already works for k ≳ 65 (R_w = 100), against k₁ ≈ 1.1·10³ in the sup norm (122).

**Minimal repair:** a **W-weighted Hilbert space** for k ≥ 1, with ‖Wu_k‖ in H²_β and L² data. It restores the bridge via Agmon. The weights cost:
- ×11.8 on the k = 1 inverse (×6.0 at k = 2, ×3.2 at k = 4);
- a conjugation term |∇log W| ≤ 0.040 (R = 100). Multiplied by the plain inverse (171 at k = 1) this is ≈ 6.9, so it is not Neumann-small and must go inside the reference, which is 113's renorming experiment extended to whole-exterior weights.

In the weighted space, 113's L² numbers are not directly usable: they must be recomputed as ‖W K W⁻¹‖. **Net: the route REDUCES to the same two OPEN items as the sup route, namely (i) the whole-exterior reference-B inverse with its weight and (ii) the low-k ring loop, plus one new bridge lemma. It does not close.**

## 1. Inventory: every use of 12's weighted-sup exterior norm, and its L² replacement

| # | where 12/83's norm is used | sup-W version (current) | all-L² replacement (per k ≥ 1) | bound (derived; float value) | status |
|---|---|---|---|---|---|
| 1 | Exterior inverse X (12 Thm N, 83-I; 105's X) | N(u) ≤ 3.82e3·sup W²\|G\| + μ_k sup W\|m\|, μ₁ ≤ 1.85e3 | flux G ∈ L², plus an L² part m; output H¹_β | ‖u‖_{H¹_β} ≤ C_F1(k,β)‖G‖ + C_L1(k,β)‖m‖, with C_F1 = sup\|ξ\|√(β²+\|ξ\|²)/\|s\| and C_L1 = sup√(β²+\|ξ\|²)/\|s\|. At β = 1, k = 1/2/4/8: C_F1 = 81.3 / 49.4 / 37.5 / 33.8, and C_F1 → 1/ν = 32.5 for large k. C_L1 = 186 / 57 / 21.5 / 9.75. L²→L²: 1/σ_k = 171 / 42.8 / 10.7 / 2.73 ≈ 1/(νk²Ω̄²). Young with ∫\|G_λ\| gives 170.9 at k = 1, which matches the symbol, so the kernel route is sharp | **PROVED formula** (Plancherel; symbol sup by grid + Nelder–Mead, IND → arb 1-D is trivial) |
| 2 | Algebra / Lip rows, k≠0 × k≠0 → k ≠ 0 (12 Q′, 83-A C_alg = 3/2, 99 rows) | coefficient 1 × 3/2; exterior Lip(DF) ≤ 4.5 | ‖u⊗v‖₂ ≤ ‖u‖₄‖v‖₄, Ladyzhenskaya ‖u‖₄⁴ ≤ ½‖u‖²‖∇u‖² (elementary proof, §2.2) | coefficient 1/(2√2β) per pair (0.354 at β = 1) × C_alg 3/2. Z₂ proxy ≈ 0.53·C_F1(1,1)² ≈ **3.5e3**, against 4.5·(3.82e3)² in the sup design | **PROVED** |
| 3 | k=0 × k → k (v₀⊗v_k, v̄₀⊗v_k: 12 Q′ row 3; w_ee wake block) | coefficient N(v₀), scale-critical (W\|v̄₀\| → 2.19; w_ee ≈ 20–30, 105 §5.6) | ‖v₀⊗v_k‖₂ ≤ sup_{r≥ρ}\|v₀\|·‖v_k‖₂, and sup\|v₀\| ≤ N(v₀)/min W | **not scale-critical**: sup\|w₀\| = 0.2165 (R_w = 100), not 2.19. Plain-Oseen Neumann row 2 sup\|w\|·C_F0(k): 32.3 / 16.1 / 8.1 / 4.1 / 2.1 / 1.08 / **0.60** at k = 1/2/4/8/16/32/64. It is < ½ for **k > 4 sup\|w\|/(νΩ̄) = 64.5** (37 at R_w = 300, 20.5 at R_w = 1000). Below that, 113 ref B is needed (window ‖K‖ = 0.80 / 0.26 at k = 1/2, R₁ = 100) | PROVED bound; ref B is IND and window-only |
| 4 | **k≠0 × k≠0 → k = 0 (Reynolds stress) and the x̄ coupling v̄_j⊗v_{−j} → 0** (12 Q′ row 2, "exact weight match") | coefficient 1: W²\|v_jv_{−j}\| ≤ N·N | **none in unweighted L²/Hˢ** | counterexample §2.5: W\|u₀(x₀)\| ≈ 0.035·W(x₀) for a fixed-norm bump. Values 3.6 / 35 / 354 at lateral distance 1e2 / 1e3 / 1e4, and 50 at x₀ = −1e3 | **FAILS (structural)** |
| 5 | Ω-class / circulation (12 §2.3, Lemma SV, μ_k) | r⁻¹ tail admitted; μ₁ ≈ 1.85e3 | an L² field has Γ(∞) = 0 automatically (∫\|v\|² ≥ Γ²/(2π)∫dr/r = ∞ otherwise), so the Ω-class slot is not needed. ik h_Ω v_k ∈ L² goes in the m slot | ‖ik h_Ω v_k‖ ≤ k\|h_Ω\|‖v_k‖ ≤ (k/β)\|h_Ω\|‖v_k‖_{H¹_β}. The factor k is absorbed by the (1+\|k\|) weight | PROVED |
| 6 | Coupling to core via parametrix: z_ce (ext → core, 105 §5.2; needs X's output in H² on S₂, REG-𝒪) | sup-class controls no derivatives, hence X_e ⊕ H²(𝒪) | H¹ output suffices. [L, 𝒞_χ]u = (Ū·∇χ)u − ν(2∇χ·∇u + Δχ u) + ikΩ̄b + (Ū·∇)b + (b·∇)Ū − νΔb with b = ψ∇^⊥χ and Δb = ω∇^⊥χ + 2(∇ψ·∇)∇^⊥χ + ψΔ∇^⊥χ, so first derivatives only. 105's "νρ\|∇²u\|" term is an overcount | ‖comm + wake‖_{L²(S₂)} ≤ √((a/β)² + b²)‖u‖_{H¹_β}, with a, b as in el2_bridge (d). At (ρ, δ) = (60, 30), β = 1: **2.98 / 4.88 / 8.70 / 16.3** at k = 1/2/4/8. Pressure: flux data give p = R_iR_jG_ij, so ‖p∇χ‖ ≤ (c₁/δ)‖G‖ = 0.073‖G‖ **exactly**, with no oscillation or aspect factor. With ‖X‖ ≈ C_L1 the single factor z_ce ≈ 3e2 at k = 1, so the loop is unchanged: only the directional product (105 §5.3) can be small | formula PROVED; plug-ins U = 1.2, \|∇Ū\| = 0.05, sup\|w\| = 0.3 ASSUMED |
| 7 | z_ec (core → ext): ring data into Y_e (105 used flux ⊕ local L²) | needs the λ_𝒪 local-L² add-on; net-force data are not in the flux class | Y_e = flux-L² + L² natively. Net-force compact data are fine at k ≠ 0 because C_L1 < ∞ | ‖z_ec‖ ≤ θ‖[L, χ₁]^ψC‖_{→L²} (core H¹ on S₁ suffices, same formula as #6) | PROVED structure; loop OPEN as in 105 |
| 8 | Defect Y₀^e (EXT-XBAR) at k ≥ 1 | n(v̄₀⊗v̄_k) with scale-critical W-weights | ‖χ̃₂F_k(x̄)‖_{flux-L²} ≤ Σ_j‖v̄_j⊗v̄_{k−j}‖₂ + … It needs v̄_k ∈ L²(r ≥ ρ_a) for k ≥ 1. That holds for oscillating Oseen-wake harmonics (∝ e^{−κ_k x}, κ₁ = 0.0059, width √x), but ‖v̄₁‖₂² ~ ∫√x e^{−2κ₁x}dx is large (length 1/(2κ₁) ≈ 85) | finite; not evaluated (x̄_ext not built) | REDUCED; x̄_ext still OPEN |
| 9 | Z₂ interface with k = 0 (the k = 0 sup-W slot fed by L² harmonics) | — | same obstruction as #4 | — | FAILS |
| 10 | 83 SPLIT harmonic structure / Wiener | ℓ¹(1+\|k\|) < K_E, ℓ² beyond | unchanged: the harmonic norm is solid and per-k norms are Hilbert. 83-I and 83-A carry over (C_alg = 3/2) | — | PROVED |

## 2. Derivations

### 2.1 Inverse (row 1)
- On div-free fields, P(λ + ∂₁ − νΔ)⁻¹P has the scalar symbol 1/s(ξ). For f = ∇·G + m, Plancherel gives ‖u‖_{H¹_β} ≤ sup(|ξ|√(β²+|ξ|²)/|s|)‖G‖ + sup(√(β²+|ξ|²)/|s|)‖m‖, using ‖PĜξ‖ ≤ |ξ||Ĝ|.
- Uniqueness in L² (k ≠ 0): s vanishes nowhere.
- At k ≠ 0, |s|² = (kΩ̄+ξ₁)² + ν²|ξ|⁴ ≥ ν²(kΩ̄)⁴(1 + O(ν)) near the resonance ξ = (−kΩ̄, 0). This gives 1/σ_k ≈ 1/(νk²Ω̄²) (171.0 vs the closed form 170.8), C_F0 ≈ 1/(νkΩ̄) (74.50 vs 74.495), and C_F1 → 1/ν at large k.
- These are the **transported-pattern resonances**: waves e^{ikΩ(t − x₁)} are almost free for L_ext. This is the L² face of 113 ref A's failure (‖K_A‖ = 4.8 at k = 1).

### 2.2 Algebra (row 2)
- For a scalar in H¹(ℝ²): u(x)² ≤ ∫|u∂₁u|dx₁ (average the two half-lines), so ∫u⁴ ≤ ‖u∂₁u‖₁‖u∂₂u‖₁ ≤ ‖u‖²‖∂₁u‖‖∂₂u‖ ≤ ½‖u‖²‖∇u‖².
- For vectors, apply this to |u| and use Kato (|∇|u|| ≤ |∇u|).
- Then ‖u‖₄² ≤ 2^{−½}‖u‖‖∇u‖ ≤ ‖u‖²_{H¹_β}/(2√2β) by AM-GM.
- The row is ∇·(u⊗v) in flux form. Its coefficient into flux-L² is 1/(2√2β). ∎
- X's output is whole-plane (data extended by 0, 105), so no exterior-domain extension constant enters.

### 2.3 Circulation (row 5)
If ∮_{r=ρ}v·τ → Γ ≠ 0, Cauchy–Schwarz on circles gives ∮|v|² ≥ Γ²/(2πρ), so ‖v‖₂ = ∞. Hence Lemma SV's conclusion Γ_k(∞) = 0 holds on the whole space, and 12 §2.3's r⁻¹ admissibility and the μ_k Ω-class inverse are unnecessary. ∎

### 2.4 Ring terms (rows 6–7)
- The commutator formula is in the table. Its highest derivative is one: Δψ = ω and |ω| ≤ √2|∇u|.
- The gauge (105) gives ‖ψ‖_{L²(S)} ≤ ρ‖u‖_{L²(S)}.
- The septic smoothstep constants are c₁ = 2.187, c₂ = 7.51, c₃ = 134.9.
- **Pressure.** For flux data, p = R_iR_jG_ij (Riesz), so ‖p‖_{L²(ℝ²)} ≤ ‖G‖. For m-data with div m = 0, p = 0. General m gives ‖∇p‖ ≤ ‖m‖.
- This replaces 105-P's oscillation/aspect factor M_χ ≤ 7.3 on the pressure part (the ψ-cut aspect factor stays inside a).
- **Consequence:** REG-𝒪 (Oseen H² interior regularity) is **not needed** in the L² design. If 105 keeps the sup design, its commutator bound should also drop ∇²u. That is a small correction to 105 §4, not mine to edit.

### 2.5 The bridge obstruction (rows 4, 9) [PROVED]
- The k = 0 exterior row is 07's: N(u₀) = sup W|u₀| from flux data measured by sup W²|G₀|.
- Take v_j = φ(· − x₀), v_{−j} = conj, with φ a fixed smooth bump of unit L² norm (every Hˢ norm is fixed as x₀ moves).
- Then G₀ = |φ(· − x₀)|² is translated mass. Its k = 0 response near x₀ is u₀(x₀) = (∇𝔈∗G₀)(x₀) = c + o(1), with c ≠ 0 independent of x₀ (el2_bridge (a): c ≈ 0.035 at width 2).
- So W(x₀)|u₀(x₀)| ≈ c·W(x₀) → ∞: 3.6 / 35 / 354 at lateral distance 1e2 / 1e3 / 1e4.
- Hence no inequality N(u₀) ≤ C‖v_j‖_{Hˢ}‖v_{−j}‖_{Hˢ} exists, and the same holds for the x̄-coupling row v̄_j⊗v_{−j}, which has only one weight factor from v̄. ∎
- **Necessary and sufficient repair** (for the pointwise part): ‖Wv_k‖_∞ control. Then W²|v_jv_{−j}| ≤ ‖Wv_j‖_∞‖Wv_{−j}‖_∞, and Agmon on ℝ² gives ‖f‖_∞ ≤ ‖(β² − Δ)f‖₂/(2√π β), which is **0.282** at β = 1. The Fourier proof is one line: ∫(β²+|ξ|²)⁻²dξ = π/β².
- So X_k := {u : Wu ∈ H²}, normed by ‖(β² − Δ)(Wu)‖, with Y_k = W-weighted L².

### 2.6 Price of the weighted repair (IND)
- **Kernel weighting.** Young with W(x) ≤ W(z)W(y) gives ∫|G_λ|W = **2021 / 257 / 34.4 / 5.27** at k = 1/2/4/8, against the unweighted 171 / 42.9 / 10.8 / 2.82. That is ×11.8 / 6.0 / 3.2 / 1.9, harmless for k ≥ 8.
- **H² output from L² data.** This needs sup(β²+|ξ|²)/|s| ≈ (β²+k²Ω̄²)/(νk²Ω̄²) at resonance: ≈ 203 (β = 1) or 48 (β = 0.3) at k = 1. Flux-only data cannot give H² (the symbol grows like |ξ|/ν), so Y_k must be L², not H⁻¹.
- **Conjugation.** W L W⁻¹ = L − (Ū·∇log W) + ν(2∇log W·∇ + …). Here sup_{r≥R}|∇log W| = ½(1/(1+R)) + ½·max_s √(2s/r)/(1+s), giving **0.081 / 0.054 / 0.040 / 0.022** at R = 30 / 60 / 100 / 300 (proved formula, since |∇s|² = 2s/r). Times 1/σ₁ = 171 this is ≈ 6.9 at R = 100, k = 1: **not a Neumann perturbation.** It must be part of the reference, as in 113's (x/R₁)^{±½} renormings, which moved ‖K‖ by only 10–16 % in the window.
- **Z₂ order of magnitude.** Agmon 0.28 × ‖A‖² with ‖A‖ ≈ 203·11.8 ≈ 2.4e3 at k = 1 gives Z₂ ~ 1.6e6. That is comparable to the sup design (99: rows ≈ 2e5; formula ≈ 6.6e7), so the Z₂ gain of the unweighted design (3.5e3) is lost.

## 3. Does the Hilbert structure buy the NK closure at k ≥ 1?

| NK ingredient at k ≥ 1 | unweighted L² | weighted-Hilbert (W·H², L²) | sup-W (12/83, current) |
|---|---|---|---|
| inverse about e₁ | ✓ (171 at k = 1) | ✓ (~2e3 at k = 1) | ✓ (3.82e3 formula) |
| wake block, k ≥ 65 (R_w = 100) | ✓ plain Oseen | ✓ (weight factor ≤ 1.1 at k ≥ 64) | only k ≥ 1.1e3 (122) |
| wake block, 1 ≤ k < 65 | 113 ref B, window ‖K‖ ≤ 0.8 (R₁ = 100); whole-exterior OPEN | ref B with weight: **not computed** | OPEN |
| k ≠ 0 algebra | ✓ 0.354 (β = 1) | ✓ Agmon 0.282 | ✓ 4.5 |
| bridge into the k = 0 row | **✗ (counterexample)** | ✓ | ✓ |
| ring coupling | H¹, exact Riesz pressure (better) | H² needed again (weighted H² output) | H² (REG-𝒪) |
| certification of ‖K^m‖ | verified SVD/Lanczos (Hilbert) ✓ | same, with weight conjugation ✓ | no Hilbert tool: sup-norm operator norms need kernel majorants |
| low-k ring loop z_ce·z_ec | O(1e2) per factor; directional product OPEN | same | same |

The real advantage of Hilbert structure is that **‖K^m‖ is certifiable by verified linear algebra**, whereas the sup norm has no comparable tool. That advantage survives in the weighted version. The unweighted version breaks at the k = 0 interface.

## 4. Status

| item | status | evidence |
|---|---|---|
| Inventory of every use of the 12/83 norm at k ≥ 1 (10 places) | CLOSED | §1 |
| L² inverse constants per k (C_F0, C_F1, C_L1, 1/σ_k) | CLOSED as formula (PROVED); values IND (arb 2-variable sup is trivial) | el2_symbols.log |
| k ≠ 0 algebra in H¹_β, coefficient 1/(2√2β) | **CLOSED (PROVED)** | §2.2 |
| circulation automatic in L² | **CLOSED (PROVED)** | §2.3 |
| ring commutator needs only H¹; pressure exact via Riesz | **CLOSED (PROVED)** (also corrects 105 §4's ∇²u term) | §2.4 |
| plain-Oseen L² wake Neumann for k > 64.5 (R_w = 100) | REDUCED (PROVED bound; sup\|w₀\| Oseen plug-in) | el2_symbols.log |
| **all-L² unweighted exterior closes NK at k ≥ 1** | **REFUTED**: the bridge into the k = 0 sup-W row is impossible | §2.5, el2_bridge (a) |
| weighted-Hilbert repair (Wu ∈ H², L² data) | REDUCED: structure consistent; costs ×11.8 (k = 1), conjugation 6.9 must enter the reference; 113 must be recomputed as ‖WKW⁻¹‖ on the whole exterior | §2.6 |
| **Minimal missing input** | (1) whole-exterior ‖(WKW⁻¹)^m‖ for ref B at 1 ≤ k ≤ 64 (window localisation lemma + weighted conjugation + x̄ mean flow), verified-SVD certified; (2) directional ring loop (105 §5.3), unchanged; (3) x̄_ext harmonics in W·L² | — |

## 5. Self-referee

1. **Is the counterexample legitimate for the actual Y?** 07's k = 0 data norm is sup W²|G|, and the Reynolds stress enters F through 12 Q′ row 2 at coefficient 1. The bump translated along x₂ has fixed Hˢ norm for every s, and G₀ is a positive mass. The scalar proxy kernel (k = 0 scalar Oseen gradient, not the tensor) is used only to show c ≠ 0. For the tensor, the local Stokeslet part alone gives c ≠ 0. ✓ The argument is not a constant issue: W(x₀) is unbounded.
2. **Could the k = 0 slot be changed instead?** 124 (referee) excludes L² at k = 0. A weighted-L^p flux slot at k = 0 still needs a W-weighted local mass of G₀ bounded (by the same bump argument), so a weight on the harmonics is needed in every variant. ✓
3. **Symbol sups** come from a polar grid (4000 radii × 721 angles) plus Nelder–Mead. They match closed-form resonance values to 4 digits at k ≤ 8. At large k, C_F0 exceeds 1/(νkΩ̄) (the lateral maximum ≈ 1/√(2νkΩ̄) takes over). This is consistent.
4. **Ring plug-ins** (U = 1.2, |∇Ū| = 0.05, sup|w| = 0.3 on the ring, ρ/δ layouts) are ASSUMED, not read from pol_k16. They affect only the size of a single factor, which is not decisive: the loop is directional.
5. **The weighted-Young factors** use 12's majorant (|K₀(w)| ≤ K₀(Re w)). The true ratio may be smaller, and ×11.8 is an upper estimate.
6. **Z₂ comparisons** are order-of-magnitude only (‖A‖ ≈ single-harmonic constants; ring and core blocks omitted).
7. **Not done:** actual weighted ref-B window runs, because 113's scripts are not mine and there was no run budget. This is the first computation to do if the weighted route is pursued: add W-conjugation to wknp_ops and compare ‖WKW⁻¹‖ against 0.80.
