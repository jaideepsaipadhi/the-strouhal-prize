# 296 — Pruning the open ledger: what the final theorem actually needs

Inputs: 02 v62–v63, 105, 117, 255, 270–274, 282, 289–295, scripts/a291/291_A_BUDGET300.md, scripts/a294/294_Z1_OFFDIAG.md.
No computation beyond the arithmetic below (floats, IND). No other file edited.

## 0. The key question (A1): can the street theorem be deleted?

**No. At R₀ = 300 it cannot.** Three independent reasons:

1. **Theorem A is k = 0 only.** 270 is the mean-wake (similarity) chain: level 1, level 2, b0_A, Z2_00. The k ≠ 0 harmonics on x ≥ R₀ are a separate block S (294 §1 notation; 271 title "all harmonics" is the *street* framework, not Theorem A). The coupling enters only as O16 (A ← S Reynolds forcing, Lip_{0k}) and O17 (loop). Theorem A has no row that inverts the k ≠ 0 operator. So "group A handles x ≥ R₀ directly" covers k = 0 only.
2. **The street has not decayed by x = 300.** Spatial rate γ₁ = 4.75e-3 (orbit end) / 3.83e-3 (v29 end) (271 l.7–8; x-units, cf. 274 l.115 S_max ≈ 4000 ⇔ γ₁s ≈ 19).
   A₁(300) ≈ A₁(200)·e^{−100γ₁} = 0.80·0.622 = **0.50** (orbit) / 0.80·0.682 = **0.55** (v29). This matches 274 l.5 (≈ 0.6·A₁(200)).
   The perturbative threshold is A₁* ≈ 0.085–0.090 (274, 289). The ratio is **≈ 5.5–6.**
   Pushing R₀ to make Theorem U (perturbative, no enclosure) valid needs e^{−γ₁(R₀−200)} ≤ 0.09/0.80. That means R₀ − 200 ≥ 2.19/γ₁, i.e. **R₀ ≳ 660 (orbit) / ≳ 770 (v29).** This assumes A₁* stays ≈ 0.09, which is IND. Also, 274 freezes μ, γ₁ at their R₀ = 200 values. The core already stalls at R₀ = 300 (v63 pod: M = 48 angular under-resolution). So this route is not available now. It is recorded as the **only** deletion route for A1.
3. **Perturbative absorption into the exterior Oseen X also fails at low k.** 105 l.248: the accumulated-phase proxy is 14.8/k at R = 100 and 4.7/k at R = 10³. Interpolated at R = 300 it is ≈ 8/k (∝ R^{−½}, IND). The time-coupled wake is perturbative only for |k| ≳ 8–10. Harmonics k = 1…~8 beyond R₀ need a non-perturbative inverse: the U′ enclosure (283 U′/U′-NK CLOSED abstract; 289 non-causal core, Fredholm).

**Verdict A1: REQUIRED** (the U′ pod enclosure of the street on x ≥ R₀ = 300, with A₁(300) measured, not extrapolated). A first saving: run trace242 at r = 300. A₁(300) ≈ 0.5 rather than 0.80 shrinks the enclosure task, but does not remove it.

## 1. Table

| item | verdict | reason |
|---|---|---|
| **A1** global-in-x street enclosure | **REQUIRED** | §0. Theorem A is k = 0 only. A₁(300) ≈ 0.50–0.55 ≫ A₁* 0.09. The removal route (R₀ ≳ 660–770) is not available. The input to use is A₁ at R₀ = 300, not 0.80 |
| **A2** street↔A coupling q′ 0.96 vs Z1 0.20 | **MERGE into A1** (partly REMOVABLE) | q′ is the Neumann/Perron contraction of the *street-internal* majorant (294 O18; 274 floored weights). Under U′-NK the street block is **inverted by enclosure**. Its inverse then sits in ‖A‖/Z2, and Z1 carries only the enclosure defect plus the S↔A loop Lip_{0k}Lip_{k0} (O16/O17). The "0.96 > 0.20" comparison is a category error and is dropped. **What stays REQUIRED:** O17 (Lip_{k0}, not computed) and implementing the A_{0k} triangular row (O16, "not implemented in 01/102/291") |
| **A3** core↔ring: ‖E‖ ≤ 0.207 or ‖YX‖ = 0 | **REMOVABLE (the A₃ route); MERGE the remainder into "117-T transparency + K0"** | 294 §0.5 shows A₃ can never fit the budget at IND ‖E‖ (thresholds 13–2e3). So ‖E‖ ≤ 0.207 is a dead route, not an owed item. Delete it. 117-T (PROVED) gives XY ≡ 0 and E³ = 0 under T1–T3, and the E-part needs no smallness (117 l.59). **What remains** is that the *certified discrete* C satisfies T1–T3 up to a defect booked as Z₁·‖YX‖ (117 S3), plus REQUIREMENT K0 (O8, k = 0 weighted Y_c). O7/O8 Perron numbers are STALE (294) and are not to be computed |
| **A4** 105 flux-data norm; is H² needed? | **REMOVABLE (c): downgrade the 𝒪-slot of X_e from H² to H¹** (one check owed) | H² enters only through L_𝒪 and the ring commutators (105 l.91, 188, 205–206, 236). (i) [L,χ₂]v = −2ν∇χ·∇v − νΔχ v + (Ū·∇χ)v needs v ∈ H¹(𝒪). The p₂∇χ₂ term needs p ∈ L². (ii) ‖∇·(u_c⊗v_e + v_e⊗u_c)‖_{L²(𝒪)} ≤ ‖u_c‖_∞‖∇v_e‖₂ + ‖v_e‖_{L⁴}‖∇u_c‖_{L⁴} + (sym.). The core side is H² (from X_c) and the exterior side H¹ ∩ sup (83's norm), so H¹(𝒪) suffices. (iii) B(v_e,v_e) uses the sup class plus ∇v_e ∈ L². Divergence-form data give exactly H¹ (290 (C) referee). So REG-𝒪 at H¹ is bounded on the flux class, and the 2λ_𝒪‖∇·G‖ repair plus the Z₂^e ×39.4 blow-up are unnecessary. **Owed:** re-read 105 l.188 ("need at most ∇²u") and confirm that no term there has two derivatives on v_e. If one does, integrate by parts against the test function (Y_c is a Stokes-pairing / H⁻¹-type residual, 105 l.54) |
| **B1** outer tail \|η\| > 7 w-symmetry correction (293) | **MERGE into B3** (absorb, b) | 293 l.57: bounded by sup\|G′(w − e^{η²/4})\| ≲ e^{−49/4} ≈ 5e-6 relative, on the condition w ≤ e^{η²/4} on the tail (check from the r8c config, one arb line). This sits far below the loop margin and below the ln B margin 0.075. It is one more additive term in the B3 rerun |
| **B2** street nonlocal constant recompute (~1.3) | **REMOVABLE (a), superseded by A1** | c_nl/n′₁ feeds only the *analytic* Perron majorant (Theorem U). Even the gauged value is ≈ 1.3 > 1 (289 §1c), so that majorant cannot close at any A₁. Under U′ the nonlocal BS block is part of the enclosed operator, not a perturbation constant. Keep Lemma C as a structural lemma (CLOSED), and drop the numeric recompute |
| **B3** rerun 291 budget (b0_A 19.37, a_U 0.0633) | **REQUIRED** (cheap) | The 0.640·K_tr threshold, Z2 1650.1 and ln B margin 0.075 all depend on b0_A, which rose 15.95 → 19.37 (+21 %). Z2_00 = b0_A C_M/√R₀ rises 1.73 → ≈ 2.11. The total Z2 changes by < 0.1 %, but Y/η do not, so the rerun is needed. Absorbs B1 |
| **B4** a_U + sup\|w_A\| ≤ 0.0633 | **REQUIRED** | ln B < 64.0 (291) is conditional on it, and the margin is 0.075. Nothing else supplies it (292: only model c_N fits). An orbit/far-field input |
| **B5** (b′) variable-κ lemma | **REQUIRED, but REROUTE** | The frozen-κ factor 1.48 (Δln B ≤ 0.39) cannot go into ln B (margin 0.075). Alternative already in the architecture: book (1−κ)∂_τk as a source in Z1_Mr. Z1_Mr already contains F₀ʳC_∂τ (255 l.96) and is folded by 265/268, so ln B is untouched. Cost: C_∂τ (owed anyway) and ε_f = sup e^{−τ/2}\|f₀\| (orbit). Not redundant with 282's κ (different object: φ→k conversion) |
| **B6** exterior K* x·y gate 1.32 at K = 120 | **REQUIRED → MERGE into orbit inputs** | The constants are CLOSED arb (c_z, c_ee, e_z, 286 Lemma 286.1). Only Λ₀, Λ₀′, Λ_W1 (pol_k16 stand-ins) are missing, so this is not a separate math item |
| **C** cuw_pod C_u^W sup; pod244/259 grids | **MERGE into orbit inputs** | Pure orbit sups and grids. No mathematics left |

## 2. Orbit-delivered inputs: pruned

| input | verdict | note |
|---|---|---|
| drag enclosure | **WEAKEN** to D ≤ 1.47 only | Lemma M covers (0, 1.47] (282). The chain runs at the worst end D = 1.47 |
| D3 b (κ_d drift row) | REQUIRED | O2 (ΔlnB +0.011) |
| Y_int, K_tr, η | REQUIRED | the NK inequality itself |
| t (and t₂), dp_ext/t rows | REQUIRED | 291 tail [6, 57], (t, t₂) POD |
| R_k at R = 7 | **REDUNDANT unless used beyond 272** | 199/236 at R = 7 CLOSED arb (272). Check that no live doc reads R_k from the orbit |
| trace242 | REQUIRED, **at r = 300** | A₁(300) and a₂, a₃ for A1/O16 |
| gs_sup/usup, w_R | REQUIRED | a_U (B4), C_U (277) |
| Λ₀/Λ₀′/Λ_W1 | REQUIRED | B6, O10–O13 |
| I2/interior inputs | REQUIRED | 273 T (CLOSED arb at pod; ln B recompute in B3) |
| rerun286 | MERGE into B6 | same Λ inputs |
| strongres3 | REQUIRED only if it is the C-residual (Y_c) | otherwise diagnostic |
| sups of f₀[x̄], ∂_ηf₀, B_w | REQUIRED | O4 (Z1 = 0 iff the rows are certified sups) and ε_f for B5 |
| M-decay | REQUIRED | the 271/274 ‖M‖ input to the street enclosure |
| probe, k = 1 DtN test | **REMOVABLE** | diagnostics. 271 replaced the model DtN by the k = 1 block of 𝕃 |
| frozen-ring grids, element-density | **REMOVABLE from the ledger** | implementation, not theorem inputs (they enter only via the certified Y_c / defect) |

## 3. Minimal remaining ledger

1. **[A1+A2] Street U′ enclosure** on x ≥ 300 for |k| ≲ 8–10. Inputs: trace242 at r = 300, M-decay. Plus the S↔A coupling: O16 implemented, O17 Lip_{k0}.
2. **[A3] Ring loop:** the certified C satisfies 117-T (T1–T3) up to a Z₁·‖YX‖ defect, and REQUIREMENT K0 (k = 0 weighted Y_c).
3. **[A4] Norm repair** = downgrade the 𝒪-slot to H¹, plus one check of 105 l.188.
4. **[B3+B1] Rerun 291** (b0_A 19.37, a_U 0.0633, tail term).
5. **[B4]** a_U + sup|w_A| ≤ 0.0633.
6. **[B5]** (b′) booked in Z1_Mr via C_∂τ (not in ln B).
7. **Orbit sups:** Λ₀/Λ₀′/Λ_W1, C_u^W, gs/usup, w_R, f₀ rows, D3 b, (t, t₂), Y_int/K_tr/η, D ≤ 1.47.

Removed: B2, the ‖E‖ ≤ 0.207 route, the O7/O8 Perron numbers, the H² repair and the Z₂^e ×39.4, the probe/DtN-test/grid items, and the q′-vs-Z1 comparison.

## Referee (v64)
**ACCEPTED_WITH_NOTES.** No load-bearing item wrongly deleted; A1 REQUIRED is right (Theorem A is k = 0 only).
- **B1 was mis-sized**, not mis-removed: the 5e-6 estimate dropped the weight w (297 §2.1: ε = 0.0196, O(1)·s coefficient). It stayed merged into B3, so no harm, but the "≪ margin" claim is false.
- **B5 reroute was over-optimistic**: "ln B untouched, cost C_∂τ" — 297 shows the cost is 1.56× the whole Z1 budget. B5 reverts to REQUIRED: variable-κ mean-value lemma (or F₀ʳ ≤ 0.309).
- **B2 removal** is conditional on A1 being done by enclosure (U′); if A1 falls back to any Perron majorant, B2 returns.
- **A4** was right in substance (297 §1.1 confirms), but missed the Ω-class data, which H¹ does not bound k-uniformly.
- "R_k at R = 7 REDUNDANT unless…" is an unchecked conditional; leave it in the ledger until the grep is done.
