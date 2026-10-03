# 294 — Off-diagonal Z1: enumeration, per-block bounds, assembly against 291's NK condition

2026-10-01. Inputs: 105 (§§4–6, v55/v60/v62 amendments), 112, 230, 248 + Referee, 254, 255 + Referee, 260, 263, 265, 268, 270, 274, 276, 285, 286, 291; 02 v50–v62a.
Script: `scripts/a294/z1budget294.py` (python-flint arb, <1 s). It computes the budget and the odd-order price. **No other file edited; 02 not edited.**
Labels: PROVED / CLOSED (arb) / REDUCED / IND / POD / OPEN / FAILS.

## 0. Verdict

1. **The budget is small.** At b = 294, 291's condition (1−Z1)²(1−η)/K_tr ≥ 0.640 gives Z1_max = 1 − √(0.640·K_tr/(1−η)) (arb):
   - K_tr = 1: **0.200** (η 0), 0.157 (η 0.1), 0.106 (η 0.2).
   - K_tr = 1.25: 0.106 (η 0).
   - K_tr = 1.56: 8e-4.

   Every off-diagonal block, the diagonal remainder and η share this budget.
2. **Bookkeeping.** In 105's taxonomy the ring couplings z_ec/z_ce, w_ee and z_K are **Z₀** (structural), not Z₁. 291 absorbs Z₀ into η. Whichever label is used, they spend the same budget: (1 − Z₀ − Z₁)² ≥ 0.640·K_tr at η_rest = 0. This file books them all as "off-diagonal".
3. **Group A internal off-diagonal (η-core ↔ η-tail) is ≡ 0** under 255's single-solution reading (B). This is a tautology: the costs move into the diagonal (Z1_Mr, folded to 0 by 265/268) and into B_tail. What remains is two small items: (b′) and the row-mismatch residual.
4. **The parametrix off-diagonal blocks are not bounded.** At IND level they **FAIL** the budget by large factors:
   - The low-k ring loop at k = 0 has Π_c ~ 6e3 in L² (112 §6, intrinsic; REQUIREMENT K0 OPEN).
   - The plain Perron product z_{c→e}z_{e→c} is ≥ 1.7 at every k ≤ 16 (112).
5. **New finding: the odd-order parametrix A₃ (112-L) is incompatible with 291's budget.** Its Z2 price (1 + ‖E‖ + ‖E‖²)² multiplies the 0.640 threshold. The route can pass only if ‖E‖ ≤ 0.207 (arb, η = Z1 = 0, K_tr = 1). At the IND ‖E‖ values the threshold becomes 13 (k = 16), 46 (k = 4) and 2e3 (k = 1). **A₃ is therefore not a way to close the low-k loop in this NK.** The loop must be closed inside the inverse instead: either a directional/sector weight (105 §5.3, LOOP-d) or by putting the ring coupling into C/X itself (a wake-shaped D₂, or W1 as a third parametrix element).
6. **Total Z1 off-diagonal: OPEN.** No numeric total can be assembled honestly. The NK inequality for group A at R₀ = 300 stays **OPEN**, and is now blocked by the parametrix couplings, not by the diagonal.

## 1. Enumeration (every off-diagonal block that touches group A)

Notation:
- **c** = interior core C on D₂ (105).
- **A** = group-A far-wake inverse on x ≥ R₀, which is the W1/C3 inverse replacing w_ee at k = 0. It has an η-core (|η| ≤ η_b) and an η-tail (T_G).
- **S** = street, the k ≠ 0 low harmonics on x ≥ R₀ (271/274, Theorem U′).
- **X/X_A** = the exterior Oseen inverse and the G3 tail inverse at |k| ≥ K.

| # | block | definition (source) | bound | status | orbit inputs needed |
|---|---|---|---|---|---|
| O1 | A: η-core → η-tail, M[f₀] across η_b | 255 §1.2 (a). Reading (A) gives ≈ 6.1e3 (REJECTED); reading (B) gives **≡ 0**, relocated into Z1_Mr | 0 (B). Z1_Mr folded ≡ 0 (265, 268 at R₀ ≥ 250; loop 0.302 at R₀ 300, 291) | **CLOSED (structure)**; the fold itself is REDUCED | f_r rows F₀ʳ, F₁ʳ, B₀ʳ at x ≥ R₀ = 300 (POD; the R = 100 stand-ins carry ×1.5 margin, 268) |
| O2 | A: cut commutator with the drift, (b) | 255 §1.3 → C_mv′ (in B_tail, not Z1) | Δln B_tail +0.011 (E) | REDUCED (float) | κ_d (sup of the drift row b, orbit) |
| O3 | A: variable κ = 1 + e^{−τ/2}f₀ in the mean-value window, (b′) | 255 §1.3 | frozen-κ factor ≤ 1.48 ⇒ Δln B ≤ 0.39. The ln B margin is only 0.075 (291 §1), so **this does not fit if it lands in ln B** | **OPEN** (lemma not proved). Possibly binding through ln B, not Z1 | ε_f = sup e^{−τ/2}\|f₀\| on the window (orbit) |
| O4 | A: η-tail rows vs f₀[x̄] mismatch | 248 R(a): Z1 = 0 iff the T_G rows are sups of f₀[x̄] itself | 0 if the rows are certified sups | **POD** | sups of f₀[x̄], ∂_ηf₀, the tail row B_w = sup e^{τ/2}\|(w′/w)b\| ≤ 3.5 B₀ (266) |
| O5 | c → A/X ring, z_ec (105) = z_{e→c} (112 arrows) | θ‖[L,χ₁]^ψC + p₁∇χ₁‖_{Y_c→Y_e} | k ≥ 1: a = 0.74 (IND, 112 §5). The high-k floor 0.72–0.93 is ψ plus pressure and is **not** e^{−κg} | formula PROVED; values **IND**; true-C multipoles OPEN | sup_{S₁}\|Ū\|, \|∇Ū\| (x̄ on the ring); certified C on D₂ at R₀ = 300 (new orbit, 268 §interior) |
| O6 | A/X → c ring, z_ce | θ⁻¹‖[L,χ₂]^ψX + p₂∇χ₂ + χ₂B_wX·1_{r<ρ_b}‖_{Y_e→Y_c} | b_loc + cw_loc = 2.9 (k 16) … 65 (k 1) (IND). K_Y crude 4.4–5.2, not in the tables | formula PROVED; values **IND**; REG-𝒪 upper bound OPEN | the B_w term needs Ū − e₁ on [ρ₀, ρ_b] (x̄). At k = 0 this term is the group-A wake itself |
| O7 | ring loop k = 1…16 | Π_c = ‖XY‖_{Y_c→Y_c} (112-L) | 0.08–0.15, only at (R₁, R₂) = (20, 10⁴) with w < w*_k (0.017 at k = 1). R₂ = 100/200 fails at every R₁ | **REDUCED (IND)**. This is incompatible with the R₀ = 300 core layout unless R₂ ≫ R₀ | true C; w (wake share) |
| O8 | ring loop k = 0 | same, in L² | Π_c 5.7e3–1.3e4 | **FAILS in L² (intrinsic)**. REQUIREMENT K0: weighted (flux ⊕ FORCE) Y_c, with C certified in it | C in the 12-type weighted norm at k = 0 (orbit-dependent) |
| O9 | Π₂ leakage of ring data | 230 | Δw ≤ 0.185 λ_𝒪 θ z_ce | closed form (m = 0); m ≥ 1 IND | none |
| O10 | high-k K-split leakage z_K, c-row (tail → c) | 105 v55: ‖Π₁(z_K 1_{r<ρ_b})‖ ≤ c_z‖z_K‖, c_z = 12.8852 | enters the x·y gate | c_z **CLOSED arb** (249/260) | Λ₀ = sup Σ\|U_j\| ≤ 0.8837, Λ₀′ ≤ 0.9070 (pol_k16 stand-in; **POD**) |
| O11 | z_K e-row (tail → e, r < ρ_b) | e_z = 3.7645 | in Δw_ee^tail | **CLOSED arb** | Λ₀ (POD) |
| O12 | z_K·1_{r≥ρ_b} c-row | c_ee = 12.0415 | in the x·y gate | **CLOSED arb** | Λ (POD) |
| O13 | z_K flux slot r ≥ 50 | 276/285 at θ_𝒪 = 30.646 | 3.83e-3 / 3.07e-3 (W2/W0) | REDUCED (IND, S1W) | Λ_W1 = Σ sup_{r≥45} W\|U_j\| |
| O14 | high-k ring loop, K ≥ 120 | x·y gate ≤ 2.0 | band D x·y 1.3243 at K = 120, decreasing (286); ext K* 1.394e6 / 2.170e6 (260) [v68 DTN: 1.5175e6 / 2.3658e6; band D x·y 1.405 with m = 0 ×1.03 (316)] | **REDUCED** | pol_k16 Λ/core stand-ins → production orbit (POD) |
| O15 | Δw_ee^tail total at K* | 260 + 285 | 0.1566 (W2) / 0.1376 (W0) at λ_𝒪 0.4 [v68 DTN: 0.1476 / 0.1296] | REDUCED | as O11–O13 |
| O16 | A (k = 0) ← S (k ≠ 0), Reynolds forcing | 254: block-triangular row A_{0k} (moved into ‖A‖, b₀ ×(1 + Lip_{0k})) | Lip_{0k} = 2A₁c_N‖γ_k‖; c_N 0.023–0.15 (model) / 0.97 (modulus) / 7.47 (chain) | **REDUCED**; the A_{0k} architecture is **not implemented** in 01/102/291 | A₁ (trace242: 0.80 PROVISIONAL), ‖γ_k‖ (not computed) |
| O17 | S ← A loop, Lip_{0k}·Lip_{k0} | 254 §3. Z1 keeps only the loop and the A_{0k} approximation error | Lip_{k0} ≤ ‖L_k⁻¹‖(sup\|∇ω̄_k\|·a-row + sup\|U_k\|·G-row): **not computed** | **OPEN** | ω̄_k, U_k sups (orbit/street), ‖L_k⁻¹‖ from U′ |
| O18 | S internal core ↔ tail (Theorem U′) | Z1′ = q_T + G_core c_in c_out | q′ 0.96 (floored, model A₁ 0.3). At realistic A₁ (0.80) Theorem U fails; U′ pod enclosure required. Skeleton couplings off by ×85, explained in 284 | **OPEN** (U′ CLOSED as a theorem; numbers POD). q′ 0.96 alone exceeds the 0.20 budget | A₁, c_J, c_N from the R = 200 trace (c_J,eff 0.33–0.43, IND); Γ_core, G_core (POD) |
| O19 | Ω rank-one, E_Ω | absorbed into C's border (105 §5.2), except χ₂B_wζ | joins w_ee | REDUCED | ζ = X((1−χ₁)ikū) per k (x̄) |

w_ee itself (the diagonal exterior wake block, ≈ 20–30 as a perturbation) is not off-diagonal. It is listed here only because O6 at k = 0 and O19 inherit it: group A **is** its inverse.

## 2. Analytic or arb closures available now
- **O10–O12 constants:** c_z, e_z and c_ee are CLOSED arb (249/260). Only the orbit sups Λ₀, Λ₀′ and Λ_W1 are missing.
- **O1/O2 structure** is PROVED (255 B, 265 fold).
- **Budget and A₃ price:** `z1budget294.py` (arb):

| route | threshold that replaces 0.640 | passes at η = Z1 = 0, K_tr = 1? |
|---|---|---|
| plain A (Perron) | 0.640 | needs z_off ≤ 0.200. **IND z_{c→e}z_{e→c} ≥ 1.7 ⇒ FAILS** |
| A₃, ‖E‖ = √2.1 (k 16) | 13.2 | FAILS |
| A₃, ‖E‖ = √5.2 (k 4) | 46.0 | FAILS |
| A₃, ‖E‖ = √48 (k 1) | 2.0e3 | FAILS |
| A₃, any ‖E‖ | 0.640(1+e+e²)² < 1 ⇔ **e ≤ 0.2071** | only if the plain loop is already small |

  Caveat: this applies the full ‖A₃‖² to group A's Z2. A block-wise Z2 (the cross terms B(u_c, v_e) live on 𝒪 only, through L_𝒪) could lower the price. It would need a block-resolved Z2, which does not exist (OPEN).

## 3. Assembly

  Z1_total = Z1_diag + z_off,
  Z1_diag = Z1_Mr(folded) ≡ 0 [REDUCED] + Z₁^c (C's certified defect, OPEN at R₀ = 300) + O4 [POD],
  z_off   = ρ(𝐌_low-k) [O5–O9, O19; FAILS IND at k = 0, OPEN k ≥ 1] ⊕ high-k gate [O10–O15; REDUCED] ⊕ street loop [O16–O18; OPEN].

- **NK condition:** (1 − Z1_total)²(1 − η)/K_tr ≥ 0.640.
- **Status: OPEN, and at IND level FAILS.**
  - The k = 0 ring loop in L² is O(10⁴).
  - The k ≥ 1 plain Perron is ≥ 1.7.
  - The street's q′ (0.96 even in the favourable model) is above the 0.200 total budget.
  - Each of these alone exceeds the budget.
- **What could still close it within 291's normalisation:**
  - (i) Fold the ring loop into the inverse, so it never appears as a Neumann term. Candidates are LOOP-d sector weights, or C/X with the coupling built in. The same lesson as 263 → 265: a Neumann at budget 0.2 is hopeless, a fold is not.
  - (ii) REQUIREMENT K0 at k = 0.
  - (iii) A pod U′ enclosure with q′ ≲ 0.1, or the street absorbed into A's block-triangular inverse with the loop measured.
  - (iv) Z₁^c from certinv at R₀ = 300.

## 4. Orbit inputs, exact list
1. f_r rows F₀ʳ, F₁ʳ, B₀ʳ at x ≥ 300 (O1); sups of f₀[x̄], ∂_ηf₀, κ_d, ε_f (O2–O4).
2. sup |Ū|, |∇Ū| on S₁, S₂; Ū − e₁ on [ρ₀, ρ_b] (O5, O6).
3. Certified C on D₂ for the R₀ = 300 layout, at every k ≤ K_d and at k = 0 in the weighted norm (O5, O7, O8; Z₁^c).
4. Λ₀, Λ₀′, Λ_W1 from the production orbit (O10–O15).
5. A₁, c_J, c_N, ‖γ_k‖, sup |∇ω̄_k|, sup |U_k|; Γ_core, G_core (O16–O18).
6. ζ per k (O19).

## 5. Status per block (summary)
| status | blocks |
|---|---|
| CLOSED | O1 (structure), O10/O11/O12 constants |
| REDUCED | O2, O9, O13, O14, O15, O16, O19 |
| POD | O4; every Λ; f_r rows |
| OPEN | O3 (b′), O5/O6 values, O7, O17, O18, Z₁^c, block-resolved Z2 |
| FAILS (IND) | O8 (k = 0 L² loop), plain Perron k ≤ 16, A₃ route at IND ‖E‖ |

Stale pointer: 291 §4 cites "(248)" for the off-diagonal terms. The group-A internal part was settled by 255 (B) and 265/268. The open off-diagonal terms are the parametrix and street blocks (O5–O8, O16–O18).


## Referee (v63, 2026-10-01)
ACCEPTED_WITH_NOTES. The enumeration (O1–O19) and the arb budget Z1_max = 0.200 (K_tr = 1) are accepted. Items 4 and 5 are **not new and partly stale**:
- **O7/O8 are stale.** The plain Perron ≥ 1.7 and the k = 0 L² loop Π_c ~ 6e3 are 112's majorants. 117-T (CLOSED in the ledger, v22/23) proved XY ≡ 0 for a transparent core, so these are "bounds on zero". The live quantity is 117-R's edge reflection (OPEN, input (R)), not REQUIREMENT K0. Relabel O7/O8 from FAILS to OPEN (117-R).
- **The A₃ price is known from 116.** Thm 116-1 has Z₂ × σ_m², and 116 already recorded σ₃² ≈ 3.1e3 at k = 1 and that the ee block YX dominates (116 S3). What 294 adds is the explicit clash with 291's 0.640 threshold: e ≤ 0.2071 (arb). That is a correct and useful quantification.
- **The clash is real only while σ₃ is bounded by the product majorant.** 116 S3's lever (a direct ‖YX‖_{Y_e→Y_e}) and the caveat in 294 §2 (a block-resolved Z2) both remain.
- **STRUCTURAL BLOCKER:** the street q′ (O18) is ≥ 0.96 > 0.20 budget, and the σ₃ price is incompatible with 291's normalisation unless ‖YX‖ is certified small or the ring is folded into the inverse. Both are architecture-level.
