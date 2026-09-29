# 102 — Rerun of 84's NK assembly with the v23 weighted-tail inputs (101)

2026-09-28, round v23. Script `scripts/r101_nk.py` (log `r101_nk.log`, `r101_nk.json`, ≈4 min). The script imports r78_param, r78_nk, r78_thresh, a4b_assemble and kn0_rows without modifying them. **02 and every other proof file are NOT edited.**

Everything below is FLOAT and INDICATIVE. The algebra is from 84/101; the placeholders are 84's P4 set (z_ce = 0.05, L_ℓg = 0.01, κ_Q^B = 4, A_core = 3000, C_hmK = 45).

**Z₀ is now the exact Perron root** of the unscaled 5×5 matrix (groups c, t, g, e, ℓ). This replaces 84's θ-grid minimum, which was too coarse near ε* (grid 1.21 vs Perron 0.80).

**The target** F* = (1−Z₀)²/(2Z₂‖A‖) is maximised by Nelder–Mead over (θ_T, θ_g, θ_ℓ, θ_e ≤ 1), started from the Perron scaling and 16 other starts.

## 1. Inputs (all recomputed from `kn0_rows.json` / `kn0_rows.LR`, K_E = 290, Λ = 6.025)

| input | 84 / 99 | v23 (this run) | how |
|---|---|---|---|
| C_TA | 2.354e4 | **680.8** (and 300, the 101 low-k-corrected estimate) | (Σ_{\|k\|<K} cta(k)²)^½ (L101-1) |
| S_R / S_H | 1.385e5 / 1.53e4 | **3689 / 26.6** | weight removed (L101-2) |
| T_L / T_H | 3.22e6 / 2.8e5 | **4.059e4 / 636** | weight removed (L101-2) |
| (J,t) row S_Jt | 1.96e4 (99), 1.905e4 (84) | **474** | bjt·(S_R′+S_H′) |
| (c,t) row S_Om_t | 1.76e5 (99), 7.66e4 (84) | **1757** | 2(Σc_ct(k)²)^½ |
| (t,t) row S_tt | 1.67e5 (99), 2.72e6 (84) | **1966** | btt·(T_L′+T_H′) |
| E×T row S_gt | 1.60e7 | 1.60e7, and the variant **6.06e5** | the variant redoes 84 §5.2 with ‖(1+j)a‖₁ ≤ √(2K−1)‖a‖_{ℓ²(w)} and ‖a‖₁ ≤ 1.511‖a‖_{ℓ²(w)} (elementary, not refereed) |
| S_gg (E×E) | 8.52e5 | unchanged | tail-free |
| E_x | 1343 | **40.2** (87-G) and 5.29 (87-N, conditional) | — |
| g←P̃ | 0 / c_P | **G_P = 0.665** (98 at α = 1, REFEREE MF4) | booked as in r78_thresh: P̃ in the e group, which also gives t←P̃ and c←P̃ |
| A_t / A_g / d / Γ̂_E / ρ̂ | — | 194.6 / 770.2 / 2.214 / 0.376 / 0.548 (K = 290) | 84 design, unchanged |

101's quoted numbers (681, 3.69e3, 4.06e4) are reproduced exactly.

**K_E = 160.** The 78 Ê/joint design at K = 160 exists, but it has **ρ̂ = 4.97**: the joint block is not invertible. A_t and A_g at 160 are therefore **UNAVAILABLE**.

The K = 160 run uses 290's design and is labelled OPTIMISTIC. It gives C_TA = 675 and rows 471 / 1633 / 1575, and the results match K = 290 to within 1%.

Since 101 L101-3 needs only K_E ≳ 160, **K_E = 290 remains admissible and is the operative value.**

## 2. Results (K_E = 290)

### 2a. P̃ booked as 98/MF4 require (P̃ in the e group): FAIL at every ε

| C_TA / E_x | Perron at ε = 1e-6 / 1e-5 / 1e-4 / 3e-4 | ε* | loop t←P̃·e←t | loop g←P̃·e←g |
|---|---|---|---|---|
| 681 / 40.2 | 8.69 / 8.69 / 8.71 / 8.76 | none | **53.1** | 22.2 |
| 681 / 5.29 | 7.50 / 7.50 / 7.52 / 7.57 | none | 53.1 | 2.93 |
| 300 / 40.2 | 6.77 / 6.77 / 6.79 / 6.83 | none | 23.4 | 22.2 |
| 300 / 5.29 | 5.15 / 5.15 / 5.17 / 5.22 | none | 23.4 | 2.93 |

The failure is a new loop that MF4 did not name. The P̃ column enters row t as t←P̃ = g_Tℓ^Y d G_P = 0.078. That closes the loop **t→e→t with product g_Tℓ^Y d·G_P·C_TA**, and it closes it before the g-loop does.

The θ-free conditions are:
- **G_P·C_TA < 8.5**, i.e. C_TA < 12.8 at G_P = 0.665;
- **G_P·E_x < 1.81**, i.e. E_x < 2.7.

No other single constant can rescue this. At ε = 1e-5 the single-constant thresholds on C_TA, E_x, z_ce and L_ℓg are all "none". **G_P must drop ×95** (681/40.2) or ×31 (300/5.29).

### 2b. P̃ with its own θ_P and no P̃ row feeding back (OPTIMISTIC: requires the P̃←(t,g) row entries to be ≲ 1/(0.078·C_TA)-small)

| C_TA / E_x | Perron at ε = 1e-6 / 1e-5 / 1e-4 / 3e-4 | **ε*** | best F* (ε ≤ 1e-6) | F* at ε = 1e-5 / 1e-4 | Z₂ over the F = 1e-12 need |
|---|---|---|---|---|---|
| 681 / 40.2 | 0.368 / 0.508 / 0.979 / 1.41 | **1.07e-4** | 2.2e-15 | 1.8e-15 / 5.5e-19 | ×450 |
| 681 / 5.29 | 0.363 / 0.483 / 0.924 / 1.33 | 1.28e-4 | 3.5e-15 | 3.2e-15 / 1.7e-17 | ×290 |
| 300 / 40.2 | 0.359 / 0.453 / 0.819 / 1.17 | 1.87e-4 | 6.5e-15 | 5.5e-15 / 3.5e-16 | ×155 |
| 300 / 5.29 | 0.354 / 0.419 / 0.732 / 1.05 | **2.62e-4** | **1.4e-14** | 1.3e-14 / 2.4e-15 | ×70 |

- These rows use the S_gt variant. With 84's S_gt, F* is ≈ 5–10% lower, because the row is not binding.
- **Windows** (681/40.2, ε = 1e-7): θ_T ∈ [100, 1.8e4], θ_g ∈ [18, 3.2e3]. The optimum is θ = (150, 29, 630, 0.09).
- **84's result was ε* = 7.6e-7 and F* = 1.8e-18.** Here ε* rises by ×140–350 and F* by ×10³–10⁴.

**What binds Z₀ at ε = 3e-4** (single-constant thresholds, the others as inputs):

| C_TA / E_x | C_TA | z_ce | ε | E_x, L_ℓg alone |
|---|---|---|---|---|
| 681 / 40.2 | < 108 (**×6.3**) | < 0.016 (×3.1) | < 1.07e-4 (×2.8) | cannot fix |
| 300 / 5.29 | < 254 (×1.18) | < 0.043 (×1.17) | ×1.14 | cannot fix |

At ε = 1e-4 everything already passes with slack.

**What binds the target** (every case): Z₂ is dominated by row S, i.e. **a_SS × Lip_S(core)**.
- **a_SS** is dominated by θ_ℓ·C_hmK (the lift inverse 45 × θ_ℓ ≈ 250–630, ≈ 1–3e4 ≫ A_core = 3000). θ_ℓ must exceed θ_g·Γ̂_E d G_ℓ ≈ 12θ_g, because G_ℓ = 14.4 at α = 1.
- **Lip_S(core)** is (L₀ + L₁/σ_b)·C_alg·θ_e⁻² with θ_e ≈ 0.09. The ×120 comes from 78's 1/θ_e² guard, and θ_e < 1 is forced by the c←e edge z_ce/θ_e.
- **The T-row Lip rows are no longer relevant:**
  - S_Jt, S_Om_t, S_tt contribute ≤ 30 against a core term of 5e4;
  - S_gt (84 value) contributes 2.8e3, and 108–850 in the variant;
  - S_gg contributes ≤ 1e3–1e4.
  - **84's "ceiling from the T-row Lip rows" is REMOVED by 101.**

## 3. Answer: which single constant now binds

1. **As booked (P̃ in e, per 98/MF4): G_P binds.** The loop t←P̃·e←t = g_Tℓ^Y d G_P C_TA = 53 needs **G_P ×95 smaller** (C_TA 681, E_x 40.2, ε = 1e-5), or ×31 in the best case (300/5.29). Nothing else can close Z₀ at any ε.
2. **If P̃ is decoupled** (own θ_P, with its row shown harmless): **C_TA binds** at the working ε = 3e-4, by **×6.3** (681 → 108); z_ce by ×3.1 is the alternative. Closure at ε ≤ 1e-4 needs nothing further.
3. **Target:** the best is F* = 2.2e-15 (681/40.2), up to 1.4e-14 (300/5.29), against 1e-12. That is short **×450 (×70)** in Z₂. The binder is **the core Lip × θ_e⁻² guard combined with the lift loop's θ_ℓC_hmK in a_SS**, not a tail constant.

## 4. Status table

| item | status | evidence |
|---|---|---|
| v23 inputs recomputed (C_TA 681, S_R 3689, T_L 4.06e4, rows 474/1757/1966) | CLOSED (float; the bookkeeping is L101-1/2) | §1, log header |
| A_t/A_g at K_E = 160 | CLOSED (negative): ρ̂ = 4.97, no joint block; 290's design used and labelled OPTIMISTIC | §1 |
| Z₀ with the g←P̃ booking of 98/MF4 | **FAIL**, Perron ≥ 5.1 at all ε; the new t-loop G_P·C_TA is binding | §2a |
| Z₀ with P̃ decoupled | REDUCED: Perron < 1 for ε < 1.07e-4 (681/40.2) to 2.62e-4 (300/5.29); conditional on the P̃-row | §2b |
| target F ≥ 1e-12 | OPEN: F* ≤ 1.4e-14, short ×70–450; the binder is a_SS (θ_ℓC_hmK) × core Lip θ_e⁻² | §2b |
| 84's T-row Lip ceiling | CLOSED (removed by 101) | §2b |
| S_gt in ℓ²(w) (variant 6.06e5) | REDUCED (elementary, not refereed; non-binding) | §1 |

## 5. Self-referee

- **R1. The P̃ booking decides everything.** r78_thresh places P̃ in the e group (θ_P = θ_e), and that yields t←P̃ and c←P̃ as in 98 §0.
  - 98 lists t←P̃ = 0.0719θ_T/θ_P. That is with its own θ_P and the α = ½ G_P; at α = 1 it is 0.078.
  - With a separate θ_P, the loops t→P̃→t and g→P̃→g still close through the **P̃ row**, which nobody has derived. P̃ is determined by the exterior velocity, so P̃←(t,g) is expected to be of order C_TA and E_x. **§2b is therefore an optimistic lower bound, not a pass.**
  - 98's F-2 (a direct t←P̃ ≈ 119θ_T/θ_P) is NOT included. If it is present it makes §2a worse.
- **R2. Is the removal of w_k from the rows legitimate?** Yes, for the output-weight splitting w_k ≤ w_jw_{k−j} (L101-2).
  - The high-output pieces S_H′ and T_H′ are small (26.6, 636). I bounded them without w_k by the same splitting, which is valid since the tail inputs are ℓ²(w).
  - Every other old Lip row stays valid, because ‖·‖_{ℓ²} ≤ ‖·‖_{ℓ²(w)}.
  - **Not checked:** the A-blocks involving Y_T (g_T, TT) are assumed unchanged in ℓ²(w). L101-3 carries the tail inverse over with C̃_w, but g_T = 86 is not re-derived.
- **R3. The Perron root is exact for the Z₀ matrix. The target is optimised locally** (Nelder–Mead from 17 starts); F* could be low by ≲ ×2.
- **R4. Placeholders.** z_ce = 0.05, L_ℓg = 0.01, κ_Q^B = 4, A_core, C_hmK = 45, and the 78 composites are all unchanged. §2b's ε* is sensitive to z_ce (the threshold is 0.016 at 681/3e-4). 88 shows L_ℓg = 0.1 is wrong, but not what the true value is.
- **R5. C_TA = 300 is 101's estimate, not a derived bound.** E_x = 5.29 is conditional on 87-N (REFEREE: REDUCED). The rigorous-ish pair is 681/40.2.
- **R6. Everything inherits** 99's float far-region Λ_R and the v̄/G_A plug-ins (REFEREE 99 item 1).
