# 254 — Explicit Reynolds-response column w_R: the k = 0 exterior split w_A = w_R[x̄] + w̃

Inputs: 251 Referee R8 (group A's k = 0 data contain g_R ⇒ N0 ~ A₁²; recommendation to subtract an explicit response), 251 §1.1/§1.4 (source s, σ_R ≤ 2·1.355ΣA_k²),
243 (rows a₀^W = 0.9438N0, e, e_α, Lemma G; R2: n0/n1/m2 are gains per unit data), 242 (Lemma E, Lemma S, C_{1/8} = 1.5832, γ₁, R3/R5/R6), 232 (centre exterior, Lemma H/M/O),
195 §3 (Theorem A, conditional on A-i…A-vi), A_ROUND4 A2 (Y_A: g = Σω_{−j}u_j^⊥, q = Σu_j·∇ω_{−j}, D1 = window-L² of ν^{½}x²q) and R14 (f0/f2/k1 split), ROUTE_B_MATH Lemma A.
ν = 2/65, R₀ = 200, β = ⅛. Both parameter ends are quoted (253: D ∈ [1.36, 1.47]):
- orbit end: Ω = 0.45660, D = 1.4557, γ₁ = 4.75e-3;
- v29 end: Ω = 0.4365432, D = 1.3635, γ₁ = 3.83e-3.

A₁ := A₁(R₀) (242 trace, H_β). The three instances are 0.3 (242's guess), 0.86 (R5 transfer) and 1.63 (the R = 100 stand-in value).

Script: `scripts/a254/wr254.py [Ω D γ₁]`, env `TWIST` (profile phase twist θ in φ̂ ∝ e^{−η²/4+iθη²}) and `MODE` (`exact` | `mod` = modulus majorant of q). It is numpy float, **IND**, ~70 s on one thread (n = 561, |η| ≤ 14, dτ = 0.008; n = 801/dτ = 0.004 gives identical digits). Outputs are `out_*.txt`.

## 0. Verdict
| item | status | key numbers |
|---|---|---|
| 1 Definition of w_R := 𝓛_A⁻¹P⊥q_R[x̄_ext], plus the flux border δD_R | **DEFINED** (§1). Well-posed iff q_R[x̄_ext] is in Theorem A's data class, and that fails on the η-tail: **REDUCED** | — |
| 2 Choice of operator: exact Oseen vs group-A 𝓛_A (with deficit) | **decided: 𝓛_A**. With exact Oseen, the ε cross terms leave **≈ 17 %** of the Reynolds data in w̃, which is not residual-sized | D_w(S_cross)/D_w(S_R) = 0.17 (cancelling model), 0.18 (modulus), 0.13 (θ = ¼) |
| 3 New data class for Theorem A (w̃) | **CLOSED as bookkeeping** (§2). N0(w̃) becomes residual-sized + O(A₁r) + O(r²) | R8's "N0 ~ A₁²" moves into the explicit column |
| 4 Y: w_R enters x̄ exactly; the residual gains only explicit terms | **CLOSED as bookkeeping**; the sizes are **IND** | Y₀ += 𝓛_A-solve enclosure + w_R·∇ω_R (A₁⁴: D_w 1.6e-5 … 3.3e-2 per A₁⁴); Y_k += w_R·∇ω_k + u_k·∇ω_R (≈ 4e-4·A₁³) unless the street is marched with w_R in Ū |
| 5 Z1/Z2: Reynolds difference 2B(x̄′,h) + B(h,h) | **REDUCED**. It goes into a **block-triangular** A (row A_{0k}), not into Z1. Z1 keeps only the loop Lip_{0k}Lip_{k0} and the A_{0k} approximation error | Lip_{0k} = 2A₁c_N‖γ_k‖; c_N = 0.023–0.15 (IND model), 0.97 (modulus), 7.47 (Theorem-A gain chain) |
| 6 Bounds on w_R (sup, W-weighted, gradient) in terms of A_k | **IND** (model march). The rigorous chain (Theorem-A gains + Lemma S) is **×8–300 loose and useless**, so w_R must be **enclosed directly (POD/arb)**, not bounded through Theorem A | §4 table. At A₁ = 1.63: sup\|∇w_R\| ≈ 3.7e-4–4.3e-3 (model), 1.7e-2 (modulus); sup\|w_R\| ≈ 2.4e-3–1.1e-2 / 0.105 |
| 7 Effect on 232's ∇w_A ≲ 1e-2 target and on 250 R2's drift hypothesis (sup\|w\| ≤ 0.011) | **finding** | w_R meets both in the phase-cancelling model for all three A₁ (marginal: sup\|w_R\| = 1.1e-2 at A₁ = 1.63, θ = ¼). The modulus majorant fails both at A₁ ≥ 0.86. The drift must carry w_R explicitly: u_* = 1 − ε − sup\|w_R\| − sup\|w̃\| |
| 8 Momentum transfer (flux mode of the response) | **finding (IND)** | δD_R = √ν∫ηφ_R(∞) ≈ **0.0105·A₁²** (0.028 = 1.9 % of D at A₁ = 1.63). This is the gap between the mean deficit's momentum at R₀ and the drag D, and it goes to the A1 border |
| Overall | **REDUCED** | the split removes O(A₁²) from Theorem A's data. What remains: the direct enclosure of w_R (POD), the q_R η-tail (242 §4 item 5), U = {r > R₀, x < R₀} (251 2d), and ‖γ_k‖ (242 §8 item 7) |

## 1. Definition

### 1.1 Objects
- **Approximate street x̄_ext.** Take the k ≠ 0 exterior of the centre to be the **242 one-way march** (deficit in the operator, N_k dropped) from the r = R₀ traces ω_k(R₀). The alternative is 232's production closure:
  - that closure uses a harmonic U_k and Oseen-extended ω_k, and the pair is inconsistent (curl U_k ≠ ω_k);
  - its Reynolds stress would be the stress of a field that does not solve the k ≠ 0 rows (232 1f: q_k = 19), so the difference would not be small.

  Consequence: the 242 march becomes part of x̄. Its own k ≠ 0 exterior residual (νφ_xx, the c-division, frozen-x BS, N_k) goes into Y_k. That is 242 §8 items 1–2, unchanged.
- **Reynolds forcing of x̄** (A_ROUND4 A2, sign as in 251 §1.1):
  q_R[x̄] := Σ_{k≠0} ū_k·∇ω̄_{−k} = 2Re Σ_{k≥1}(ū_k·∇ω̄_{−k}).
  - It is odd in η (Fix(S): ω_k is even for odd k, u_k is odd, v_k is even).
  - In similarity form it becomes the source S_R := ν^{½}x²q_R of φ_τ = φ_ηη + (η/2)φ_η + φ + S (φ = ν^{½}xω).
- **𝓛_A** is the group-A linear k = 0 exterior operator (OU + ε-deficit coupling εM, bordered by the flux mode, 195 §3), on x ≥ R₀ with **zero trace at x = R₀**.
- **The column:**
  w_R := 𝓛_A⁻¹P⊥S_R,  δD_R := √ν∫ηφ_R|_{τ=∞}dη = √ν∫₀^∞∫ηS_R dη dτ (the flux component; adjoint mode η).
  - P⊥ removes the flux mode, and δD_R is carried by the A1 scalar border (§5).
  - The interior side keeps its own Reynolds stress, inside the Galerkin x̄ on r ≤ R₀.
- **The NK unknown's k = 0 exterior** is w_A = w_R + w̃. Here w̃ is the new Theorem-A unknown.

### 1.2 Why 𝓛_A and not exact Oseen (item 2)
- With w_R := (∂ₓ − νΔ)⁻¹q_R, which is explicit-kernel and arb-friendly, the mean equation leaves this term in w̃'s data:
  S_cross = ν^{½}x²(u_D·∇ω_R + w_R·∇ω_D).
- It is linear in w_R with an ε-sized coefficient. In the model it is **17 %** of S_R in the data norm, for every profile tried (table §4, row c).
- 17 % of an O(A₁²) datum is still O(A₁²), so R8's problem survives at 1/6 strength.
- Options:
  - Use 𝓛_A. Then S_cross is exactly inside the operator.
  - Or Neumann-iterate the exact-Oseen column in ε. Each pass costs one explicit solve and gains ×~0.17·(gain); three passes give ~5e-3 relative.
- **Decision: 𝓛_A**, with the ε-Neumann iteration as the arb fallback if 𝓛_A's discrete enclosure is too costly.

## 2. Theorem A's new data class (item 3)
The true mean equation, written in 243/251 Oseen form around e₁ − u_D, with x = x̄ + h (h_k := k ≠ 0 part, h₀ = w̃):

  𝓛_A w̃ = g_D + [q_R[x̄ + h] − q_R[x̄]] − w_R·∇ω_R − (w_R·∇ω̃ + w̃·∇ω_R) − w̃·∇ω̃ + (S_R − P⊥S_R ↦ border) + ρ_R,

- ρ_R is the enclosure defect of the computed w_R (it is 0 for an exact solve);
- q_R[x̄ + h] − q_R[x̄] = **2B(x̄′_ext, h_k) + B(h_k, h_k)**, with B(a, b) := Σ_k a_k·∇b_{−k} symmetrised.

| data piece | order | enters |
|---|---|---|
| g_D (deficit-profile residual) | residual | Y (unchanged, 251 σ_D) |
| ρ_R, w_R·∇ω_R | enclosure radius; A₁⁴ | **Y (new)** |
| 2B(x̄′, h_k) | A₁·‖h‖ | A_{0k} (block-triangular inverse), §3 |
| w_R·∇ω̃ + w̃·∇ω_R | A₁²·‖w̃‖ | Z1 (k = 0 diagonal); move into 𝓛_A if it is not small |
| B(h_k, h_k), w̃·∇ω̃ | ‖h‖² | Z2 |
| g_R on U = {r > R₀, x < R₀}, and the η-tail of q_R beyond the certified ETA | street tail | Y. **Its size is REDUCED** (242 §4 item 5; 251 2d) |

- Result: **N0(w̃) ≤ n0·[Y-pieces] + Z-terms**, i.e. of residual size plus O(r).
- 243 §3's "N0 ~ 2e-5" and Lemma G ≈ 94√(G·σ) then apply to **w̃**, provided σ is also split: σ(w̃) = σ_D + σ(ρ_R, w_R·∇ω_R) + O(A₁r). 251 §1.4's σ_R ≈ 2–7 disappears from w̃.
- The price is that the O(A₁²) object is now w_R, and its bounds are explicit (§4).

Data-class caveat:
- Theorem A's data norm is D_w(S) := sup over unit τ-windows of (∫‖S‖²_w dτ)^{½}, with w = e^{η²/4} on |η| ≤ 6 and e⁹(|η|/6)^{6.92} beyond.
- On |η| ≤ 6 any L² source is admissible.
- Beyond 6, S must decay faster than |η|^{−4.46}. For q_R this needs the k ≠ 0 street's η-tail:
  - Lemma S-type |u_k| is bounded but not decaying;
  - the M″/V″ barriers give only |ω_k| ≲ (1+s)^{−½} ~ |η|^{−1}.
  **Not sufficient ⇒ REDUCED** to the Gaussian-tail property of the true ω_k (the k ≠ 0 analogue of Theorem A; 242 §4). The frozen-x local-α closure does give exponential η-decay of u_k (rate α√(νx), α = 0.4564), but it is IND.

## 3. Y, Z1, Z2 (items 4–5)

**Y.** x̄ now contains w_R exactly, so the k = 0 exterior residual loses q_R entirely. It gains:
- (i) ρ_R. For a direct arb enclosure this is the solver radius.
- (ii) w_R·∇ω_R. Model D_w(S_NL) = 1.6e-5·A₁⁴ (cancelling), 1.9e-3·A₁⁴ (θ = ¼), 3.3e-2·A₁⁴ (modulus). At A₁ = 1.63 (A₁⁴ = 7.06) that is 1.2e-4 / 1.3e-2 / 0.23. It is explicit, so it can alternatively be moved into a second column w_R^{(2)} := 𝓛_A⁻¹(−w_R·∇ω_R) (A₁⁴-order, same machinery).
- (iii) Unless the 242 march is run with Ū ∋ w_R, the k ≠ 0 rows gain w_R·∇ω_k + u_k·∇ω_R. Its modulus-model sup is 0.0396·0.00886 + 0.029·2.6e-3 ≈ **4.3e-4·A₁³** (A₁ = 1.63: 1.9e-3). That is far above residual size, so **the street must be marched with w_R in the mean** (one fixed-point pass street ↔ w_R). The pass contracts by ≈ Lip_{0k}·Lip_{k0}, the same loop as Z1 below.

**Z1/Z2.** The Reynolds difference is Lipschitz in h_k.
- Per unit perturbation of the ring trace (in the same H_β trace norm, same profile class):

  ‖𝓛_A⁻¹P⊥·2B(x̄′, h_k)‖_{group-A norm} ≤ **2A₁·c_N·‖γ_k‖_{X→H_β}·‖h‖**,  c_N := N0(w_R)/A₁².

- Its placement:
  - With a block-diagonal A, this sits in Z1 as the off-diagonal (k ≠ 0 → k = 0) block. The model numbers below make Z1 < 1 impossible to guarantee unless ‖γ_k‖ is small.
  - **Recommended: block-triangular A with A_{0k} := −𝓛_A⁻¹P⊥·2B(x̄′, ·)·A_{kk}.** The one-way part then leaves Z1. It raises ‖A‖, and hence b₀, by the factor (1 + Lip_{0k}).
  - What remains in Z1:
    - the loop Lip_{0k}·Lip_{k0}, where Lip_{k0} ≤ ‖L_k⁻¹‖(sup|∇ω̄_k|·a-row + sup|U_k|·G-row), the effect of w̃ on the street through Ū and ∇Ω̄;
    - the approximation error of A_{0k} (if A_{0k} is built from a truncated/finite-rank B).
  - Z2 receives 2c_N‖γ_k‖² (from B(h, h)) plus 251's w̃·∇ω̃.

| A₁ | Lip_{0k}/‖γ_k‖: model (θ = 0 … ¼) | modulus | Theorem-A chain (n0 = 5.26, D_w mod) |
|---|---|---|---|
| 0.3 | 0.014 – 0.088 | 0.58 | 4.5 |
| 0.86 | 0.039 – 0.25 | 1.67 | 12.9 |
| 1.63 | 0.074 – 0.48 | 3.16 | 24.4 |
‖γ_k‖ is not computed (242 §8 item 7, REDUCED). **Status: REDUCED** (placement decided; constants IND/POD).

## 4. Explicit bounds on w_R (item 6)

### 4.1 Rigorous-direction chain (formula; every input IND or worse)
- Street (Lemma S; E): |u_k| ≤ C_βx^{−½}A_ke^{−γ_k(x−R₀)}, |ω_k| ≲ A_k e^{−γ_k(x−R₀)}|φ̂_k|/(x√ν), |∂ₓω_k| ≤ |λ_k||ω_k|(1 + 1.2 %), |∂_yω_k| = |φ̂′|/(x√ν·√(νx)).
- Data: D_w(S_R) ≤ 2Σ_k[C_β|λ_k|√R₀‖φ̂_k‖_w + C_β‖φ̂′_k‖_w/√ν]·A_k²·(2γ_k)^{−½}-window factor.
- The modulus majorant of this (model profile, A₁ = 1) is D_w = 1.421 (orbit end) and 1.584 (v29 end).
- N0(w_R) ≤ n0·D_w = 5.26·1.421·A₁² = **7.47A₁²**. The velocity row gives W|u_R| ≤ 0.9438·N0 = **7.05A₁²**. Lemma G with σ_R (251) is ~30A₁² unweighted.
- **Verdict:** this is ×8 (vs the modulus model) to ×300 (vs the phase-cancelling model) too loose. For A₁ ≥ 0.86 it gives sup|w_R| of O(1). **Not usable.** w_R must be enclosed directly.

### 4.2 Direct model march (IND)
wr254.py setup:
- k = ±1 only; φ̂ = c·e^{−η²/4+iθη²} with ‖φ̂‖_{H_⅛} = 1; amplitude A₁e^{−γ₁(x−R₀)};
- u₁ from frozen-x local-α BS (α = √(−λ₁²) = 0.4564 − 0.0064i);
- the k = 0 OU march from φ_R(R₀) = 0 up to x = 4900 (the response has converged, ‖φ_R‖_w flat from x ≈ 660);
- 𝓛_A's εM coupling is **not** in the solve. It is measured as S_cross (row c).
BL-leading: |∂_yu_R| = |ω_R| dominates |∇w_R|_F, and ∂ₓu_R and v_R are O(√(ν/x)) smaller.

Per A₁² (orbit end; v29 end in brackets, θ = 0 / modulus):
| quantity | θ = 0 (cancelling) | θ = ¼ | modulus majorant |
|---|---|---|---|
| (a) D_w(S_R) | 0.0315 [0.0337] | 0.391 | 1.421 [1.584] |
| (b) N0(w_R) = sup_τ‖φ_R‖_w | 0.0227 [0.0259] | 0.146 | 0.970 [1.156] |
| (c) D_w(S_cross)/D_w(S_R) | 0.17 | 0.13 | 0.18 |
| sup\|w_R\| (r ≥ 200) | 8.97e-4 [9.8e-4] | 4.22e-3 | 3.96e-2 [4.53e-2] |
| sup W\|u_R\| | 1.83e-2 [2.08e-2] | 7.30e-2 | 0.794 [0.942] |
| sup\|∇w_R\| ≈ sup\|ω_R\| | 1.40e-4 [1.49e-4] | 1.63e-3 | 6.50e-3 [7.24e-3] |
| sup W\|ω_R\| | 2.55e-3 [2.78e-3] | 2.70e-2 | 0.117 [0.133] |
| δD_R (flux transfer) | 1.05e-2 [1.20e-2] | 8.9e-3 | 0.444 (unphysical) |
Checks:
- The 243 row W|u| ≤ 0.9438N0 holds in every column (0.0183 ≤ 0.0214; 0.794 ≤ 0.915) ✓.
- The model street at A₁ = 1.63 has sup|U₁| = 0.047, against the stand-in true 0.045 ✓. Lemma S's C_βR₀^{−½} = 0.112 per A₁ is ×3.9 loose, consistent with 242 R6.

Why the phase-cancelling value is ×40 below the modulus:
- For a travelling mode, Re(u₁·iΩ̄ω̄₁) vanishes when the profile phase is η-independent.
- Only the κ/γ parts, Im α, and the profile twist survive.
- The **true** profile's phase structure (θ) decides where between the columns w_R lies. That needs the R = 200 k = 1 trace (POD).

### 4.3 Instances
Ranges are θ = 0 … ¼, then the modulus value; orbit end (v29 end ≈ +10–15 %):
| A₁ | sup\|w_R\| | sup W\|u_R\| | sup\|∇w_R\| | sup W\|ω_R\| | N0(w_R) | δD_R |
|---|---|---|---|---|---|---|
| 0.3 | 8.1e-5 – 3.8e-4 / 3.6e-3 | 1.6e-3 – 6.6e-3 / 0.071 | 1.3e-5 – 1.5e-4 / 5.9e-4 | 2.3e-4 – 2.4e-3 / 0.011 | 2.0e-3 – 0.013 / 0.087 | 9.5e-4 |
| 0.86 | 6.6e-4 – 3.1e-3 / 0.029 | 0.014 – 0.054 / 0.59 | 1.0e-4 – 1.2e-3 / 4.8e-3 | 1.9e-3 – 0.020 / 0.087 | 0.017 – 0.108 / 0.72 | 7.8e-3 |
| 1.63 | 2.4e-3 – **1.12e-2** / 0.105 | 0.049 – 0.19 / 2.11 | 3.7e-4 – 4.3e-3 / **1.73e-2** | 6.8e-3 – 0.072 / 0.31 | 0.060 – 0.39 / 2.58 | 0.028 |
Against the targets:
- **232 target |∇w| ≲ 1e-2:** met by the model at all three A₁. The modulus majorant exceeds it only at A₁ = 1.63.
- **250 R2 drift hypothesis (sup|w| ≤ 0.011):** met by the model except marginally at A₁ = 1.63, θ = ¼. The modulus majorant fails it for A₁ ≥ 0.86. Since w_R is explicit, M″'s hypothesis should be restated as inf Ū_x ≥ 1 − ε − sup|w_R| − sup|w̃|: 0.834 becomes 0.823 at worst in the model, and 0.73 with the modulus bound at A₁ = 1.63.

### 4.4 What a CLOSED w_R needs
1. The street x̄_ext as an enclosed object: the 242 march with Ū ∋ w_R, from the R = 200 traces (POD; 242 §7 run plus the march).
2. The 𝓛_A solve for S_R: the group-A OU + εM operator on a Hermite/FD basis, with the arb enclosure radius → ρ_R. Its flux projection gives δD_R.
3. Direct sups of u_R, v_R, ∇w_R, and the weighted W-rows from the enclosed φ_R (BL formulas of 243 §1.1 plus the non-BL defect row, 243 1′).
4. The q_R tail beyond ETA and on U (§2 caveat): REDUCED/OPEN, as in 242 §4 and 251 2d.

## 5. Flux border and D (item 8)
- The flux component of the response is not small relative to the D uncertainty: δD_R ≈ 0.0105·A₁² (IND, cancelling model), i.e. 0.028 at A₁ = 1.63 (1.9 % of D).
- It is the Reynolds momentum flux ∫⟨u′u′⟩dy at R₀ being returned to the mean deficit downstream.
- Consequence for 253:
  - the far-wake Oseenlet amplitude is D (total drag);
  - the mean-deficit momentum at x = R₀ is D − δD_R.
  - If group A's u_D is normalised to the orbit's C_d, the flux border must absorb δD_R. This fits inside [1.36, 1.47] but is **not** a rounding-level effect.
- The modulus majorant (0.44A₁²) is unphysical (it exceeds D at A₁ = 1.63). δD_R must also come from the direct enclosure (§4.4 item 2).

## 6. What remains (for CLOSED)
1. Enclosure of the street x̄_ext (242 march with w_R in Ū) and of 𝓛_A⁻¹P⊥S_R → **POD** (script: extend wr254.py by (a) the arb/Hermite 𝓛_A with εM and (b) the orbit trace input from trace242 json; model runtime per profile < 2 min).
2. The q_R η-tail and U-region data → **REDUCED** (242 §4 item 5; 251 2d OPEN).
3. ‖γ_k‖_{X→H_β} for Lip_{0k}, and the loop Lip_{k0} → **REDUCED**.
4. Block-triangular A with the A_{0k} row: an architecture change in the NK assembly (01/102), **not done**.
5. The Theorem-A gain constants themselves: inherited dispute (A-i Γ₁) and the D-point issue (252 R17; 253) → as before.

## Referee 253/254/255/256
- R1 Definition of w_R := 𝓛_A⁻¹P⊥S_R with the flux mode split to the A1 border: coherent. But 𝓛_A's εM contains D (A = D/√(4πν)); w_R and δD_R must be defined for the D actually used — state it on the 253 interval (only the orbit/v29 ends are quoted, not 1.47).
- R2 Block-triangular A: accepted as architecture; it moves Lip_{0k} into ‖A‖ (b₀ ×(1+Lip_{0k})) and leaves the loop Lip_{0k}Lip_{k0} in Z1. With the modulus row Lip_{0k}/‖γ_k‖ = 3.16 at A₁ 1.63, the b₀ price is not small; REDUCED is right.
- R3 **δD_R ↔ D interval**: δD_R ≈ 0.0105A₁² (0.028 at A₁ 1.63) is IND and model-dependent (θ-cancelling); modulus 0.44 is unphysical. It shifts the deficit amplitude to D − δD_R, possibly below 1.36 (see Referee 253 R7). Must be closed together with the D enclosure.
- R4 Not rerun (70 s IND script; model-level only). §4.1 verdict (Theorem-A chain ×8–300 loose) agreed.
Verdict: REDUCED, as stated.
