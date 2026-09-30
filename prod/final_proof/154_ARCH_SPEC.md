# 154 — Architecture spec after round v27: one k = 0 space, one Ω, one edge, one border, one norm per slot

2026-09-29, round v28, item 1 (consistency). This is a spec document: no scripts and no new numbers. The only arithmetic is re-combination of numbers already published, and it is marked as such.
Read for this spec: ROUND_V28_CONTEXT, ROUND_V27_CONTEXT, 02 v24–v27; docs 105, 112, 116, 117, 124, 126, 127, 130–140; REFEREE_LOG "105/106", "108–112", "113–122", "124/126/127", "130–133", "134–137", "138–141". Also consulted: scripts/gal/API.md and POD_RUNBOOK (DtN modes), and 12 §2.3 / 70 Lemma B / 108 Thm 1 (the passages cited).
**Owned: this file only.** 02 and scripts are untouched.
Labels:
- DECISION: spec choice.
- FORCED: no alternative survives the cited evidence.
- INCOMPATIBLE: a genuine conflict that changes a v28 context decision or a published claim.
- RECOMPUTE: an existing number is void or stale under this spec.
- PROVED / IND / OPEN: as in the ledger.

## 0. Summary

| slot | choice | status of the choice |
|---|---|---|
| Ω | Ω̄ = 0.4414354323 (pol_k16 HB root) is kept only as the **label**. Working interval **I_Ω = [0.4355, 0.4375]** (v29, recentred on the M = 160 root 0.4365432). Wide fallback **I_Ω^wide = [0.4355, 0.442]** stays in force until an M ≥ 350 exact-DtN root exists. Worst case per quantity (§2). | DECISION (v29, referee 154). Truth is at the low end (§2.1); Ω_lo = 0.4355 |
| edge | Core D₂ = {1 ≤ r ≤ R₂ = 100} with the **exact Oseen-e₁ DtN** (gal_bc rows A + B, `dtn='exact'`, Jacobi–Anger). Dirichlet at R_e = 1000 (k ≤ 1) is the fallback only (135). | DECISION. But **INCOMPATIBLE** with every current orbit and every C number (I4) |
| core border | Lemma B (70) kernel-filling border for (Ω column, phase row), plus the amplitude direction handled by the 137-F rank-one split (column Ea, row ℓ₂ᵀ). | DECISION. The context's claim "removes the amplitude conditioning" is **INCOMPATIBLE** with 137-F(i) (I6) |
| k = 0 exterior | X₀ = span{E_d, E_ℓ} ⊕ (L² ∩ Ḣ¹)_σ, data Y₀ = ℝ² ⊕ ∇·(L¹ ∩ L²) (130). An explicit quadratic-profile span is added (I7). | DECISION (context), sharpened. The **Oseen-e₁ reference fails** (‖K_rr‖ ≈ 2) at every R₁ this layout allows (I2) |
| k ≥ 1 exterior | Hilbert: X_k = H¹_{β,σ}(ℝ²), Y_k = flux-L² ⊕ L² (133 unweighted). **Not** 12/83's weighted sup. | DECISION (I1, v29: hybrid unrefuted) |
| core norms | Energy pair X_c = ‖∇u‖ (= ζ-L², no-slip), **Y_c = H⁻¹(D₂)** (Riesz of the rows in the Stokes a-norm), k = 0 weighted r^{∓a}, with a re-tuned. | **FORCED change** from 140's (ζ-L², L²), because of the continuum Lip (I5) |
| tails | Spatial: T*_L (139) in the same a-norm. Time: 83 SPLIT, with per-k H¹_β and weight (1+\|k\|). | DECISION; consistent with the above |
| layout | R₁ = ρ₀ = 20, χ_w on [28.9, 34.7], S₁ = [37, 50], R₂ = 100 (126/138). | DECISION. Every exterior number to date was made at R₁ = 100 (I3) |

**Net verdict.** A single consistent spec exists: an **all-Hilbert (H¹ / H⁻¹-type) NK frame** with a bordered k = 0 Oseenlet span, an exact-DtN core at R₂ = 100, and a rank-one-split amplitude mode.

It is *consistent*, but it is **not closable with the current references**. Three items are forced beyond the context decisions:
1. The k = 0 exterior reference must contain the production term u₂∂_yū₁ (130 option ii). The alternative, R₁ ≳ 3·10³, is impossible with R₂ = 100.
2. The low-k (1 ≤ k ≲ 10) exterior reference must contain w_{±1} (harmonic-coupled) and, at k = 1, the shear (132 §4–5).
3. The orbit and every C number must be recomputed at **M ≥ 350**, because the exact DtN does not exist below that (gal_bc threshold).

§5 lists every stale number.

## 1. Slot-by-slot specification

### 1.1 Geometry and parametrix (105/112/117, unchanged in form)

**Operator.**
- A₃ = A(I − E + E²), with A = χ₁CΠ₁ + χ₂X̂Π₂, Π_i y = ∇^⊥(χ̃_iψ_y), ψ_y|_{r=1}=0 (**v30 stream partition, 105 amendment / 182**; replaces χ̃_i) (Thm 105-NK, 116-1, 127 §1.1).
- X̂ = L_w⁻¹ is the whole-plane inverse of L_w = L_ext + χ_wB_w (Lemma 112-W).
- C is the bordered core inverse on D₂.

**Radii (126/138).** v29 reconciliation: R₁ = ρ₀ = 20 is the parametrix radius (χ₂ starts there). The exterior reference coefficients switch on through χ_w on [28.9, 34.7], so the **effective exterior radius is R₁^eff ≈ 32**. Exterior numbers quoted "at R₁ = 30" (130: 2.13; 170: Q_ij, K_E) are R₁^eff-type values: roughly right, not bounds for the χ_w profile.
- R₁ = ρ₀ = 20;
- χ_w: 0 at ρ_a = 28.9 → 1 at ρ_b = 34.7;
- S₂ = [ρ₀, ρ₀′], inside [20, 28.9];
- S₁ = [ρ_c′, ρ_c] = [37, 50];
- R₂ = 100.

**Consequences for which lemmas apply.** The exterior reference coefficients are active from r ≈ 29 outward. The **exterior slot is therefore an R₁ ≈ 30 problem**, not R₁ = 100.

- Loop: 117-T in form. The real quantities are 117-R's ρ_R, the relative defects ε (126 §2), and 127/138's ρ_R′.
- Pressure edge: 138-P (Robin). 127-P's edge term is void for the DtN edge.
- Multipole bordering 116-B: **dropped** (127 §0.4, route R3).

### 1.2 Ω

Ω enters as an unknown of the NK ball. For certification, every Ω-dependent constant is evaluated on I_Ω (arb ball) or at its worst endpoint (§2).

The DtN Ω-anchor grid (1e-3) crosses 2 anchors on I_Ω (0.436, 0.437), 7 on I_Ω^wide (v29). The certified run freezes one anchor at the production Ω* (`meta.dtn_anchor`), and the defect evaluation must reuse it (API v26).

### 1.3 Edge

- **Choice.** Exact Oseen-e₁ DtN on r = 100: row A (Laplace DtN plus drag source) and row B (exact Jacobi–Anger, factored, rank 86 at M = 603).
- **Consequence.** The non-transparency, i.e. the fact that the edge is not L_w's DtN (T2), is booked as reflection:
  - ρ_R = ρ_R^rowA (126, wake families, Dirichlet proxy ≈ 8e-3 at k = 0, 7e-3 at k = 1; IND) + ρ_R^wake (134: 2.0e-3 at k = 0, 4.0e-4 at k = 1, ≤ 3e-6 at k ≥ 2; IND, two forcings only).
- **Required.** Both need an operator-norm version (referee 134(a)) and the k ± 1 wake coupling (134(b)).
- **Fallback (135).** Dirichlet with R_e(k) = 1000 / 1000 / 300 / 100 for k = 0 / 1 / 2 / ≥ 3. With it:
  - 127-P's Neumann edge term (not 138-P) applies;
  - there is no transparency claim;
  - 140's current Dirichlet-at-100 numbers belong to **neither** option.

### 1.4 Core border

Unknowns are (c, Ω), and the phase condition is the extra row.

**The Ω/phase part.** C is certified through Lemma B (70): Â = A + uφᵀ plus a 3×3 Schur complement. This includes the drag closure s_D, which 70 item 4b flagged.

**The amplitude direction.** 137 has λ₂ = −0.0134 (IND, range −0.008…−0.017), right vector a and left vector ℓ₂. It enters as the explicit rank-one term of 137-F(ii)/(iii):

  M⁻¹ = −(ℓ₂ᵀf₁/λ₂)a_φ (+ the u_cl correction of (iii)) + M′⁻¹((I−Π)·).

- "2-D border" in this spec means: **certify M′ (deflated) with a Lemma-B-type fill (column Ea, row ℓ₂ᵀE), and carry the rank-one term exactly**. It does **not** make ‖C‖ O(1). ‖C‖ ≥ ‖a_φ‖/(|λ₂|‖Ea‖) always holds (I6).
- The drag unknown of row A (δ_{k0}·ssrc·D) and the exterior Oseenlet amplitude a_d are **one unknown**, identified through Lemma Z's force map. Likewise, lift is the core's m = 1 force functional and a_ℓ. There are no duplicate border dofs.
- **No other borders:**
  - no odd-k circulation border (§1.6);
  - no moment border (116-B dropped).

### 1.5 k = 0 exterior slot

**Space.** X₀ = span{E_d, E_ℓ} ⊕ H_σ, where H_σ := (L² ∩ Ḣ¹)_σ(ℝ²), normed by ‖ũ‖² + β₀⁻²‖∇ũ‖².
- This adds Ḣ¹ to 130's L²_σ. It is free: Lemma R's flux multiplier for ∇ũ is ξ⊗ξ/D, and |ξ|²/|D| ≤ 1/ν, so ‖∇ũ‖ ≤ ν⁻¹‖G‖₂ + c‖G‖₁. This is a one-line Plancherel extension of Lemma R. It is **not yet written: new lemma R′**.

**Data.** Y₀ = ℝ² ⊕ {∇·G : G ∈ L¹ ∩ L²}.

**Quadratic terms (I7, v29 — superseded by 170 §B).** No profile span. Q_ij := S_A P∇·(χE_i⊗E_j) ∈ H_σ by Lemma R⁺ (IND norms 1.26 / 0.51 / 0.007, ; in u⊗u the a_d a_ℓ coefficient is 1.06 = 2·0.51 + 0.043 ring, 170 §B). Cross term a∇·(E⊗ũ): K_rr class, conditional on the Stein–Weiss input as for K_rr.
> *v28 record (superseded, not spec):*
> ~~- Their responses are degree −2 (130 §6) and not in L¹-data class, so without this the Z₂ row a²E⊗E has no home.~~
> ~~- The cross term a·∇·(E⊗ũ + ũ⊗E) is not in L¹ either (E ∉ L²). It needs a K-type bound with coefficient E in place of w̄: the same Stein–Weiss argument as 130 §3, with a computable constant.~~

**Reference (I2).** S_A (Oseen-e₁) gives ‖K_rr‖ = 2.13 / 2.12 / 1.98 at R₁ = 30 / 50 / 100 (130, IND). The layout forces R₁^eff ≈ 30–32. **Spec: the k = 0 reference is S_P := (∂₁ + ū₁∂₁ + u₂∂_yū₁ − νΔ + ∇p)⁻¹ on ℝ²**, with the mean flow of the production orbit, i.e. 130 option (ii). Its Oseenlets replace E_d and E_ℓ.
- Lemma Z (no border generation) carries over verbatim, because the remainder B is still in divergence form.
- Lemma R's explicit constants do **not** carry over. A whole-plane L² bound for S_P is OPEN; it is the single hardest new item.
- Option (iii) (anisotropic weight) is kept as the alternative. It breaks Lemma R's Plancherel constants, so it is not preferred.

**Uniqueness (T3).** 131 Thm U-2 applies in X₀. Cor U-0′ needs X₀ ⊂ D-class:
- H_σ ⊂ D-class trivially;
- ∇E_d ∈ L², since the wake gradient is ~ x^{−1} over width √x, so ∫ ~ ∫x^{−3/2} < ∞;
- ∇E_ℓ ∈ L² (r⁻² potential).

This is new, one line. 131's Z₀ class is retired.

### 1.6 k ≥ 1 exterior slot (per band)

**Common norm.** X_k = H¹_{β,σ}(ℝ²) (β = 1 unless re-tuned), Y_k = flux-L² ⊕ L² (133 §1 row 1).

**Common facts (133, PROVED):**
- Algebra coefficient 1/(2√2β) × C_alg = 3/2.
- Circulation is automatically 0. In an L² data class û = Pf̂/s with s(0) = ikΩ ≠ 0, so there is no r⁻¹ tail. **This reconciles 132 §5.1** ("L² cannot hold odd k"): that statement is about 12's Ω-class data, which carries non-integrable circulation. In this spec the Ω-column datum is ∂_τx̄, which is in L² provided x̄'s exterior harmonics are (133 row 8, OPEN, EXT-XBAR).
- Ring commutators need only H¹, and pressure is exact via Riesz transforms (133 §2.4; supersedes 105-P's M_χ).

**Bridge to k = 0 (the 133 obstruction is removed).** v_j⊗v_{−j} ∈ L¹ ∩ L², because ‖·‖₁ ≤ ‖v‖₂² and ‖·‖₂ ≤ ‖v‖₄² ≤ 2^{−½}‖v‖‖∇v‖ (Ladyzhenskaya). Likewise v̄_j⊗v_{−j}. For v₀⊗v_k with v₀ = aE + ũ, use sup|E| and L⁴·L⁴.

**Bands (thresholds to be recomputed at R₁ ≈ 30 and Ω_lo; the current values are from R₁ = 100):**

| band | reference | evidence to date | missing |
|---|---|---|---|
| k = 1 | ū₁∂₁ + **shear** (ū₂∂₂ + (·)·∇ū) + **w_{±1}** block-tridiagonal in k | L² window ‖K‖ = 0.80 (R₁ = 100); needs ‖K⁶‖ at R₁ = 30 (113); sup-norm fails (132, not applicable here) | whole-exterior ‖(K)^m‖ in H¹_β with coupling, R₁ ≈ 30 |
| 2 ≤ k ≲ 10–16 | ref B + w_{±1} coupled (132 §5 "cheaper route" transplanted to L²) | ref B diagonal only, per k; coupling in L² never computed | same |
| 16 ≲ k ≲ k_O | ref B per k; j = ±1 as a Neumann term | sup rows 0.49 → 0.06 (132, R₁ = 100): an upper-type indication only | L² rows at R₁ ≈ 30 |
| k ≥ k_O | plain Oseen-e₁ in L²; k_O = 4 sup_{r≥R_w}\|w₀\|/(νΩ) | 64.5 at R_w = 100 (133 row 3); at R_w ≈ 30 sup\|w₀\| is larger, so k_O is larger (RECOMPUTE) | arb symbol sup on I_Ω (Ω_lo worst) |

### 1.7 Core slot (D₂, R₂ = 100, exact DtN)

**Norms.**
- X_c = Σ_k‖∇u_k‖_{L²(D₂)}², i.e. 140's ζ-L²; with no-slip at r = 1 it is the energy norm.
- **Y_c = H⁻¹(D₂)**: ‖y‖²_{Y} = yᴴK_a⁻¹y, where K_a is the Stokes a-Gram of the test space. This replaces 140's projected L². Reason (I5): with L² data the continuum Lip B: H¹×H¹ → L² is infinite (140 R3). S_∞ = 5.56 is a discrete constant only, and it grows log M. With flux (H⁻¹) data the continuum Lip is the Ladyzhenskaya constant, which **matches the exterior's Y_k**, so ring transfer needs no norm-change constant beyond compact-support Bogovskiĭ.
- **k = 0 weighting:** X_c⁰ = ‖r^{−a}∇u₀‖ with the dual weight on Y_c⁰. 140 found that the direction matters (data weighted up), with a = ½ operative. **a must be re-tuned in the H⁻¹ pair.** The ring conversion factor to the exterior X₀ is ≤ ρ_c^{a} ≈ 7 at a = ½ (IND arithmetic). It enters only the d-words and ε, not a loop condition (117-T).

**Blocks.**
- |k| ≤ 2 coupled, m-dense, bordered (§1.4).
- k ≥ 3 per harmonic, with a Schur/Neumann step γ (136 §2).
- Production needs the radial split r_s (136 §4).

**Spatial tail.** T*_L (139, Lemma 139-L) in the a-norm, which is the same norm as X_c. So 139's g_T ratios transfer without conversion. The outer tail (C3) is OPEN. 143 T⊥ and 145 T_B are the fallback.

### 1.8 Time tail

- 83 SPLIT: ℓ¹(1+|k|) for k < K_E, ℓ² beyond (133 row 10: unchanged in the Hilbert frame).
- Per-k slot norm H¹_β (exterior) and a-norm (core).
- The certified orbit has K ≈ 25–28 (141).
- Beyond K, only quadratic data enters, and the algebra constant 3/2 carries.

## 2. Ω and its sensitivity

### 2.1 Where the truth is

The Ω estimates by source:
- pol_k16 (16,10,M=48, **symbol row B**): St 0.14051, Ω = 0.44144.
- DNS 16,12,M64: 0.13929, still drifting (runbook).
- S2 DNS 16,14,M=160: St ≈ 0.13896 (Ω ≈ 0.4366), Cd 1.364.

This is a monotone decrease with M. The exact DtN, which is required for M ≥ 350, changes row B by ~3.9e-4 (relative, k = 0 wake centre). The production Ω* is therefore most likely **≈ 0.436–0.437**, i.e. the **low end of I_Ω**. All pol_k16 numbers are at the high end.

### 2.2 Sensitivity per quantity (IND arithmetic from published formulas; worst endpoint in bold)

| quantity (doc) | dependence | Ω = 0.436 / 0.4414 / 0.442 | worst |
|---|---|---|---|
| 131 Thm U-k: k_*(ρ₀) | kΩ > threshold | k_* = 6 / 5 / 4 / 3 / 2 / 1 unchanged at every endpoint (checked against the thresholds 2.27 / 1.83 / 1.39 / 0.97 / 0.55 / 0.30) | none |
| 133 inverse constants | 1/σ_k ≈ 1/(νk²Ω²), C_F0 ≈ 1/(νkΩ) | 1/σ₁ = 171 / 167 / 166 (133 used 0.436271 ≈ the low end) | **Ω_lo** |
| k-band threshold k_O | ∝ 1/Ω | +1.2 % at Ω_lo vs Ω̄ | **Ω_lo** |
| 132 k = 1 kernel length ℓ₁ = 1/(νΩ²) | ∝ Ω⁻² | 171 / 167 / 166 | **Ω_lo** (k = 1 diagonal grows) |
| 142 B_k (monotone in μ = kΩ) | referee 142(a) | take Ω_lo; Q_k, P_k not shown monotone ⇒ evaluate on I_Ω | **Ω_lo** / interval |
| unbordered time-mean resonance (135 raw κ₁, 138 ρ_R′(k=1), 140 diag k = 1) | distance of iΩ to the mean-flow eigenvalue μ_mf = −0.0073 + 0.4376i (135) | 0.0075 / 0.0082 / 0.0085 (pol_k16 mean). The peak half-width is 0.04 (138 scan) ≫ \|I_Ω\| | **Ω_lo** (closer to resonance). But μ_mf itself moves with the orbit's mean; these quantities are discarded in this spec anyway (§1.4) |
| bordered quantities (135 κ₁ = 2.6, 137 λ₂) | through the orbit, not through Ω directly | unknown; recompute on the production orbit | — |
| F / Cd-linear quantities (130 K_rr ∝ F; 105/131 A = F/√(4πν); 132 wake plug-ins) | ∝ deficit | S2 Cd is 1.9 % below pol_k16 ⇒ K_rr ≈ 1.94 vs 1.98 (if F scales with Cd; F_far = 1.466 includes Reynolds stress, so not guaranteed) | pol_k16 (higher F) |
| 132 coupling rows | ∝ \|w₁\|(x ≳ 100) | S2 street amplitude not yet extracted | unknown |
| exact DtN X(k, Ω) | anchor-gridded | 2 anchors on I_Ω, 7 on I_Ω^wide; off-anchor error ~3e-8 per 0.04 | freeze at Ω* |
| 134 ρ_R^wake(k = 1) | ~ e^{−R/ℓ₁} | ℓ₁ +2.5 % at Ω_lo ⇒ a slight increase, still ≤ 1e-3 | Ω_lo |

**Rule.** Every certificate that uses a gap in kΩ uses Ω_lo = 0.4355 (v29; the 0.436 column below differs by 0.1 %, and no verdict flips). The anchor count on I_Ω (grid 1e-3) is 2 (0.436, 0.437); it is 7 on I_Ω^wide. Every certificate near a resonance uses the arb interval. No published *verdict* flips on I_Ω. The one exception is unknown: bordered k = 1 quantities, which have no numbers yet.

## 3. Genuine incompatibilities (these force choices or retract claims)

| # | conflict | consequence |
|---|---|---|
| **I1** | X₀ (Hilbert k = 0) vs 12/83 W-sup harmonics. 130 §6: W-sup ⊄ X₀ and X₀ ⊄ W-sup. v29 correction: the k ≠ 0 Reynolds stresses decay exponentially downstream (130 §6), so the Reynolds-stress argument does NOT refute a hybrid. The real obstruction is the reverse coupling ũ⊗v_k and aE⊗v_k into W-sup data (ũ has no W-decay), which is unchecked. | **DECISION (downgraded from FORCED, v29): hybrid unrefuted, all-Hilbert chosen.** Under all-Hilbert, the whole exterior, hence the whole NK frame, goes Hilbert (§1.5–1.8). Every W-sup exterior row (12 Thm N, 83 Z₀ Perron 0.916, K_E = 290 constants, 99, 102 L_c = 454, 122 k₁, 132 rows, 142 staircase) is void as a proof ingredient under the all-Hilbert DECISION (i.e. only if the hybrid is abandoned) (§5). 133's "bridge REFUTED" is reversed (referee "130–133"). |
| **I2** | k = 0 reference S_A with R₂ = 100. ‖K_rr‖ < 1 needs R₁ ≳ 2–3·10³ (130, extrapolated), but the parametrix needs R₁ < ρ_c < R₂ = 100. | Option (i) of 130 is **impossible** in this layout. Raising R₂ to ≳ 5·10³ would be needed (cost ≫ 135's 24 core-harmonics at 3000). **FORCED:** production-term reference S_P (130 (ii)), OPEN. The k = 0 exterior has no candidate contraction today. |
| **I3** | Exterior evidence (113, 124, 130, 132, 133) is at R₁ = R_w = 100. Under R₂ = 100 the coefficient region starts at ρ_a ≈ 29. | Every exterior number must be redone at R₁ ≈ 30. Known direction: **worse**. 130: 2.13 at R₁ = 30. 132: \|w₁\| ×2.1 at R₁ = 50, high-k majorant k ≳ 350. 113: k = 1 needs m = 6. 131: k_* = 6 at ρ₀ = 20. |
| **I4** | The "exact DtN" edge requires M ≥ 350 (gal_bc `DTN_EXACT_MIN`; the exact X is rank-starved below). pol_k16 (M = 48) and S2 (M = 160) use **symbol** row B (3.9e-4 relative at k = 0). 134/138 used private model edges (FD HYBRID; Laplace DtN at R_out = 70). 140 used Dirichlet. | No x̄ and no ‖C‖ exists with the chosen edge. v29: 161's defect-driven M = 257–299 is superseded by M ≥ 350 wherever the exact DtN is used, so the binding size is max(350, defect M). **FORCED:** the production orbit at M ≥ 350 (doc80 M = 603 is exact mode) — consistent with 140/141's M ≈ 300 angular requirement, so no extra cost in M, but it inherits the unsolved Newton-pc problem (148). |
| **I5** | 140's core pair (ζ-L², L²) has an infinite continuum Lip (140 R3); the exterior uses flux data. | **FORCED:** Y_c = H⁻¹ (§1.7), or X_c = H^{1+} (which raises ‖C‖ more). All 140 ‖C_k‖ and targets are RECOMPUTE. |
| **I6** | Context: "2-D border (phase + amplitude)", and 137 §4(3) "removes the 1/\|λ₂\| exactly". But 137-F(i) gives ‖M⁻¹‖ ≥ ‖a_φ‖/(\|λ₂\|‖Ea‖) for **any** exact inverse. | A border without an extra equation cannot remove it. **Retract "removes"**: the 2-D border is a certification/deflation device (the 1/λ₂ piece is carried exactly and M′ is well conditioned). The budget must book ‖C‖ ⊇ 75·κ̂₂ (range 60–130). Escape: 137 row 6. If λ₂ ∝ 1/R (a far-wake transport mode), then it is a discretised piece of continuous spectrum. On the continuum with the DtN edge it may not exist in C at all (the edge exports the transport), which is testable: λ₂ on the M ≥ 350 exact-DtN orbit vs the symbol one. |
| **I7** | k = 0 Z₂ rows: a²∇·(E⊗E) and a∇·(E⊗ũ) are not in Y₀ (not L¹; 130 §6, Lemma R caveat). | **v29 (170 §B): the profile span is WITHDRAWN.** Lemma R⁺ plus Bernoulli removal give Q_ij ∈ H_σ (relative to S_A). The cross term a∇·(E⊗ũ) is in the K_rr class (conditional on the Stein–Weiss input, as for K_rr) (‖K_{E_d}‖ ≈ 1.74 and ‖K_{E_ℓ}‖ ≈ 0.12 at R₁ ≈ 30, IND). Under S_P: OPEN. |
| **I8** | 108 Thm 1-D₂ (K_E on the core) and 127-P's edge term are Dirichlet-edge statements. | For the DtN edge, 138-P replaces 127-P (done). **v29: DONE in 170 §A.** Thm 1 holds for all \|k\| ≥ K_E with the velocity traction DtN (E′) and unchanged constants; the edge mismatch Ū ≠ e₁ costs +0.67 (plug-in; w_R → #15). Open: (E′) rows in the pipeline; c_A for the DtN BC. |
| **I9** | 131 (T3) was posed in Z₀ (sup-type); 138/127 R3 used P₀ rows from (20, 10⁴) (138 S4). | Compatible after restatement. X₀ ⊂ D-class (§1.5) and Z_k = H¹₀ for k ≠ 0 already match. P₀ must be re-measured at (20, 50, 100). |
| **I10** | 126's DtN budget used κ₁ ≤ 18 and required ε₁ ≤ 1e-3; 135 gives bordered κ₁ = 2.6, but per-harmonic (blind to λ₂; referee 135(a)). | With 135/134 inputs (IND arithmetic): Π₀ = 3.7·1.07·(8e-3 + 2e-3 + ε₀) ≤ 0.1 ⇒ **ε₀ ≤ 1.5e-2**; Π₁ = 1.2·2.6·(7e-3 + 4e-4 + ε₁) ≤ 0.1 ⇒ **ε₁ ≤ 2.5e-2**. If the harmonic-coupled κ₁ carries 75κ̂₂, then Π₁ > 1 already at ε = 0. **So I6 decides k = 1.** |

**No conflict found:**
- 134 (wake edge) vs 126 (row A): additive.
- 138 Robin pressure vs the DtN edge: consistent.
- 139 a-norm vs the core X_c: identical.
- 117-T vs any core weight: the loop is free.

## 4. What stays valid unchanged

- Algebra and lemmas: 105-NK, 105-K, 105-E; 112-C/Ψ/W/L; 116-1, 116-M; 117-T/T′/R (form); 127 §1.1 and 127-A (form); 127-T (trace); 130 Lemmas R and Z (with S_A); 131 Thm U-2 and U-k; 133 §2.2–2.4; 137-F (after the proof fix); 138-P; 139-L; 70 Lemma B.
- Hilbert-frame bonus: **‖K^m‖ becomes certifiable by verified SVD/Lanczos** (133 §3). This is the main practical gain of I1.
- Orbit-intrinsic sups: 144 G_sym is norm-free and must only be rerun on the production x̄. The same holds for 131's U, g, w.

## 5. Recompute list (doc / claim → script → expected direction)

Directions: ↑ / ↓ = expected change of the number; "?" = unknown. Scripts are existing ones unless marked NEW (to be written by the owner of that item).

### 5.1 Forced by the Ω interval

| doc / claim | script | direction |
|---|---|---|
| 131 k_* table, with the real mean flow (F 1.466, not 1.39) | `u131_energy.py` (swap in the pol mean, Ω_lo) | k_* unchanged by Ω; g, w at ρ₀ = 20 ↑? (real near wake) |
| 133 symbol constants at Ω_lo, arb | `el2_symbols.py` | ≈ unchanged (already at 0.436271) |
| 142 Q_k/P_k on I_Ω, acos → arb | `ka_kernel.py` (Ω interval) | ↑ slightly (Ω_lo) |
| 132 ℓ₁ and k = 1 rows | `ek1_run.py` (Ω_lo) | ↑ ~2–3 % (and void as sup; see 5.3) |
| 137 λ₂ on the production orbit | `am_floquet.py` on the M ≥ 350 orbit | ? (I6 test) |
| 138 frequency scan, recentred on the production mean-flow eigenvalue | `s3r_rhoR.py` | discarded as unbordered; for information only |

### 5.2 Forced by the edge (exact DtN at 100, M ≥ 350)

| doc / claim | script | direction |
|---|---|---|
| **140 ‖C_k‖ (all rows)** — Dirichlet at 100, and L² data | `trr_core.py` with `GAL_DTN=exact` + NEW Y = H⁻¹ Gram (K_a) | k = 0: ↓ likely (the first-order drag-mode reflection 126 is removed) but ↑ from the H⁻¹ data norm (Poincaré-type, up to ~R₂/j₀ at k = 0) ⇒ ?; k ≥ 2: ↑ modestly (H⁻¹); coupled: ? |
| 140 target / budget (3e-14 … 4e-11) | `trr_target.py` (new ‖C‖, L = continuum Ladyzhenskaya/Agmon, τ from 138) | L ↓ (5.56 → O(0.3–0.5)); ‖C‖ ?; Y₀ in H⁻¹ ↓ ⇒ net ? |
| 140/141 S2/S3 verdicts | `trr_ynorm.py` in the H⁻¹ Y | truncation defect in H⁻¹ ↓ (smoother norm), but the verdict "fails by ≥ 10⁴" likely stands |
| 138 Π_S: c_A on the DtN-edged Ω_e (138 S2) | 121's c_A script, DtN edge | ? (Π_S ∝ √c_A) |
| 136 bcr ladder: specify the edge mode; at M′ ≤ 24 it is symbol | `bcr_pod.sh` (+ exact at production) | ? |
| 126 budget (ε₀, ε₁) | `er_budget.py` / `db_budget.py` with κ from 135 and ρ_R^wake from 134 | relaxes to ε₀ ≤ 1.5e-2, ε₁ ≤ 2.5e-2 (§3 I10), unless I6 |
| 134 operator-norm ρ_R^wake + k ± 1 wake coupling | `we_solve.py` + NEW power iteration on S₁ data | ↑ (sup over data ≥ two forcings) |
| 126 row-A wake-family residual 8e-3 | certinv2 `--rhs` (edge trace) | certify; ? |
| **108 Thm 1-D₂ / K_E** with the DtN boundary form | NEW proof, or `ke2_*` with the DtN edge | ? |
| 135 fallback κ (fine grid, harmonic-coupled, bordered) | `db_near.py 40 0.03 192 1`, then tr_common fast_block | raw ↑ (×3.6 proxy history); bordered ? |

### 5.3 Forced by X₀ + Hilbert frame (I1, I2, I3, I7)

| doc / claim | script | direction |
|---|---|---|
| 130 ‖K_rr‖ at R₁ ≈ 30 with the **S_P** reference | `k0b_ops.py` / `k0b_run.py` + NEW S_P symbol (non-constant, needs a solver, not FFT) | ↓ from 2.13 is the hope; OPEN |
| 130 ‖K E_d‖, ‖K E_ℓ‖ (E_ℓ unconverged) and NEW K with the E-coefficient | `k0b_run.py` (fix the E_ℓ O(x⁻¹) wake part) | ‖K E_ℓ‖ ↑ (still rising) |
| Q_ij norms (DONE, IND: 170 k0q_lemma.py) and ‖K_{E}‖ (DONE, IND: k0q_cross.py); certify both | `k0q_*.py` | 1.26 / 0.51 / 0.007; 1.74 / 0.12 |
| NEW Lemma R′ (Ḣ¹ part) and "X₀ ⊂ D-class" | proof (one line each) | — |
| 113 ‖K^m‖ in H¹_β, whole exterior, R₁ ≈ 30, with w_{±1} coupling, k = 1..16 | `wknp_ops.py` + ek1 coupling fields (NEW L² port) | k = 1 ↑ (R₁ 100 → 30, coupling added); k ≥ 4 ? |
| 132 all rows (sup) | void; replaced by the line above | — |
| 133 k_O at R_w ≈ 30; H¹_β output (vs L² row 1) | `el2_symbols.py` | ↑ |
| 133 bridge verdict | text restatement (Reynolds stress ∈ L¹ ∩ L²) | REFUTED → CLOSED-type (needs the lemma written) |
| 131 T3 in X₀ | restatement | unchanged |
| 12 Thm N, 83 (Z₀ Perron 0.916, SPLIT constants), 99 rows, 102 L_c = 454, 122 k₁ = 1.1e3, 142 C_TA staircase | void as proof inputs; the harmonic structure (83-I/A, C_alg 3/2) survives | — |
| 105 §5–6 w_ee / Y₀^e (EXT-XBAR) | rewrite in Y_k = flux-L²: needs x̄_ext harmonics ∈ L² (133 row 8) | OPEN |
| 112 rc_ring / 116 pxo_* P₀ rows at (20, 50, 100), H¹ commutators | `rc_ring.py`, `pxo_split.py`, `pxo_nk.py` | P₀ ↑ (smaller ring ratio) ⇒ σ₃ ↑ at k ≥ 2 |
| 138 σ₃ with the new P₀ and bordered ρ_R′(k=1) | `s3r_sigma.py` + NEW bordered-Floquet `s3r_rhoR` | k ≥ 2: ↑ slightly; k = 1: ? (I6) |
| 109/118/139 ρ̂ = 0.86 via T*_L | `qsr_lever.py` on the production operator (harmonic-coupled) | ? ; the a-norm is unchanged |
| 143 Q_m with measured G on L80f; 144 gs_sup on the production x̄ | `gs_sup.py` (+ arb base term) | ? |
| 147 QF / Y_T continuum ‖F‖ in the new Y (H⁻¹ core, flux-L² exterior) | defect_dd norms | ↓ (weaker norm) |

### 5.4 Forced by the border decision (I6)

| doc / claim | script | direction |
|---|---|---|
| 137 κ̂₂ = ‖ℓ₂‖‖a_φ‖ in the X_c/Y_c norms | NEW (transposed shift-invert, `pack_adjoint`) | ? (115 saw Riesz projectors of 10²–10⁴) |
| 136/140 bordered coupled ‖M′⁻¹‖ plus the rank-one term separately | `bcr_pod.sh`, `trr_core.py coupled 16` (+ deflation column) | ‖M′⁻¹‖ should be O(10); the total still carries 75κ̂₂ |
| λ₂ scaling with R (137 row 6) and with the edge (symbol vs exact DtN) | `am_relax2.py` at R = 50 / 100; `am_floquet.py` | decides whether I6 bites |

## 6. Status table

| item | status | evidence |
|---|---|---|
| One Ω convention (interval, worst-endpoint rule) | **CLOSED (DECISION)**; truth likely at Ω_lo | §2 |
| Ω sensitivity of published verdicts | **CLOSED (IND arithmetic)**: no verdict flips; gap quantities worst at Ω_lo | §2.2 |
| One edge | **CLOSED (DECISION: exact DtN at 100)**; **INCOMPATIBLE** with every existing x̄ and C (M < 350 or Dirichlet) | §1.3, I4 |
| One k = 0 space | **CLOSED (DECISION: X₀ + Ḣ¹; no profile span, v29)**; Lemma R⁺ and Q_ij ∈ H_σ PROVED (170); cross term conditional (Stein–Weiss); lemmas R′ and D-class OPEN (easy) | §1.5, I7 |
| k ≥ 1 exterior norm | **DECISION (v29): Hilbert H¹_β / flux-L²** | I1 |
| Core norm pair | **FORCED: H¹ / H⁻¹** (k = 0 weighted, a re-tuned) | I5 |
| Border | **CLOSED (DECISION)**; the "removes 1/\|λ₂\|" claim **RETRACTED** | I6 |
| k = 0 exterior contraction | **OPEN, no candidate**: S_A fails ×2; the only in-layout route is S_P | I2 |
| Low-k exterior (k ≲ 16) | **OPEN**: coupled reference in H¹_β at R₁ ≈ 30 never computed | I3, §1.6 |
| Recompute list | **CLOSED (list)** | §5 |

## 7. Self-referee

1. **Hybrid vs all-Hilbert (v29 rewrite).** The hybrid keeps W-sup for k ≥ 1 and X₀ at k = 0. It is NOT refuted by the Reynolds stress, since the k ≠ 0 stresses decay exponentially (130 §6). It needs the reverse coupling ũ⊗v_k and aE⊗v_k to land in W-sup data. ũ ∈ H_σ has no W-decay, so a weight must be exhibited, and that is unchecked. Until then all-Hilbert is a DECISION, not forced.
2. **I2's "impossible".** It assumes the parametrix needs R₁ < ρ_c < R₂. That is 105's support structure (χ₂ supported in r ≥ ρ₀, the overlap inside D₂). A layout with the exterior starting beyond R₂ has no overlap, and the gluing is undefined. The 2–3·10³ figure is itself an extrapolation from a Gaussian wake (130 SR5), but it would have to be wrong by ×30 to fit.
3. **I6 relies on 137-F(i), which is finite-dimensional.** If λ₂ is a discretised continuum-spectrum mode (137 row 6), the finite-dimensional lower bound still applies to every Galerkin C that contains it. So the question is empirical (does C contain it?), and §5.4 tests it. I did not assume the answer.
4. **The Y_c = H⁻¹ switch** raises ‖C‖ by an amount I cannot estimate without the run. The Poincaré-type factor quoted is an upper-type heuristic (k = 0, R₂ = 100). I mark the net direction of the target "?", not "↓".
5. **The I10 arithmetic** multiplies IND numbers (κ from a coarse per-harmonic model, ρ_R^rowA from a Dirichlet proxy, G₀ unconverged). It is a re-combination, not evidence.
6. **The Ω "truth at low end"** is inferred from three DNS sizes, one of them not saturated. Only the S2 Newton root and the production root settle it. The interval rule protects against either outcome.
7. **Not checked.** 70 Lemma B with G = [u, Ea] requires e_φᵀC = 0 and Ce = 0 for the new column (70 R3). This holds for the phase/Ω pair. For the Ea column it must be checked on the production operator.


## v35 amendment — I1 DECIDED (doc 187): hybrid k = 0 norm. k = 0 data norm ‖r ψ_f‖ (weighted H⁻¹) on r ≤ R₀ = 200, group-A similarity-weighted norm and far-wake OU inverse beyond R₀. k ≠ 0 unchanged. Lemmas H1–H6 (187 §3) open.
