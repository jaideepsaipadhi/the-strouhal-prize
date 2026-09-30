# 245: m ≥ 1 certification with the C² cut (CUT=5); outer-wall layer inside the Lemma 225 pairing; k-continuum; updated x·y

Inputs:
- 238: Lemma 238 and arb238.py. Referee finding 1 (the C¹ cut gives +∞, so switch to C²); finding 2 (core r = 100 wall layer, W ∝ k^{1/4}).
- 225: Lemma 225, the a = ½ pairing; Lemma K.
- 226: arb m = 0 at CUT = 3.
- 233: model D.
- ν = 2/65, Ω_lo = 0.4355.
- Cut: χ = 1 − (6τ⁵ − 15τ⁴ + 10τ³) on the same supports (core S = [37, 50], ext S = [20, 24]).
- Weights: D (gs_D + us_3zone; far 0.089 / 1.43) and pol_k16 (far 8.2634 / 1.3895), with the same stand-ins as 238.
- **Doc 244 (CUT = 5, m = 0) was not available** when this was written, so m = 0 is **scaled** (§4) and marked as such.

New scripts in scripts/:
- `lift245.py`: rigorous k-continuum cell bounds (§2).
- `bound245.py`: bound238 CERT = 1 with the cells, the CUT = 5 m ≥ 1 data, and the m = 0 cut-ratio scaling.
- `midk245.py` and `frozen245.py`: copies of midk225 and frozen216 with an env `CUT = 5` switch. Float only.

Data in scratchpad/d245:
- {core,ext}_{D,pol}.txt: arb238 grid output, 17 k.
- cell_*.txt: lift245 output.
- m0_fd.txt: FD m = 0 at CUT = 3 and CUT = 5.
- b245.txt: band tables.

Runtime:
- arb238 CUT = 5: main part 120–300 s, then 5–50 s per k.
- lift245: about 2.5 min per case.
- Everything ran here with OMP = 1. No pod was needed.

## 0. Verdict
| item | status |
|---|---|
| m ≥ 1, CUT = 5: sup over **all** m ≥ 1 (per-m for m ≤ 220 core / 440 ext, plus the monotone tail of 238 §2.5) of N₀, N_g, N₁, N_U at the 17 grid k, for core and ext, weights D and pol | **CLOSED (rigorous, arb)** at grid k. With a C² cut the output is in H⁻¹, so these are full bounds, not regular-part bounds. Argmax is m = 1 everywhere |
| k-continuum between grid points (Lemma 245.1: exact Bessel at k_i plus a k-Lipschitz bound for the wall solution; lifting for m > 12) | **CLOSED (rigorous)** on [120, 7680]. This removes the "W sampled only" IND item of 238 |
| k > 7680 (Lemma 245.2: lifting norms grow at most like k^{1/4}, absorbed by √(K/k)) | **CLOSED (rigorous)**; loose (§3) but not binding for K ≤ 300 |
| Outer-wall boundary layer (238 finding 2) handled in the Lemma 225 pairing | **PROVED** (§3): N̂ = sup √(K/k)N is finite, and here it is attained at k ≈ K for K ≤ 160 |
| m = 0 at CUT = 5 | **NOT DONE HERE.** The CUT = 3 values are scaled by FD CUT5/CUT3 ratios (×1.09–1.10; ext N_U at k ≥ 960 ×1.2). **HEURISTIC (IND)** until doc 244 |
| x·y at K = 120 (bound245 CERT = 1) | **D: 3.170 (FD m = 0) / 3.734 (arb-scaled m = 0). B: 1.433 / 1.728.** Target 2.0 is reached by D at **K ≥ 135** (FD) and **K ≥ 141** (arb-scaled); 238 had 125 / 134. **B closes at K = 120** (margin 1.40 / 1.16 in x·y) |
| New binding term | **ext m = 1 N_U = 6.96** (D) is larger than ext m = 0 N_U (FD) = 4.67. It is inflated by the crude viscous term V_U = 2.155 (§5) |

## 1. Grid results (arb238 CUT = 5; argmax m = 1)
sup_{m≥1}, N₀ / N_g / N₁ / N_U:

| k | core D | ext D | core pol | ext pol |
|---|---|---|---|---|
| 120 | 2.754 / 7.136 / 2.504 / **3.010** | 3.202 / 8.572 / 5.809 / **6.893** | 2.754 / 1.622 / 2.504 / 2.548 | 3.202 / 6.832 / 5.809 / 6.420 |
| 140 | 2.752 / 7.126 / 2.552 / 3.050 | 3.197 / 8.532 / 5.814 / 6.829 | 2.752 / 1.614 / 2.552 / 2.579 | 3.197 / 6.793 / 5.814 / 6.360 |
| 160 | 2.751 / 7.118 / 2.595 / 3.087 | 3.193 / 8.499 / 5.822 / 6.777 | 2.751 / 1.608 / 2.595 / 2.608 | 3.193 / 6.764 / 5.822 / 6.310 |
| 300 | 2.745 / 7.085 / 2.824 / 3.284 | 3.179 / 8.382 / 5.906 / 6.571 | 2.745 / 1.583 / 2.824 / 2.761 | 3.179 / 6.652 / 5.906 / 6.115 |
| 960 | 2.736 / 7.041 / 3.368 / 3.766 | 3.164 / 8.255 / 6.242 / 6.319 | 2.736 / 1.550 / 3.368 / 3.140 | 3.164 / 6.531 / 6.242 / 5.875 |
| 7680 | 2.727 / 6.995 / 4.859 / 5.128 | 3.151 / 8.150 / 7.438 / 6.111 | 2.727 / 1.517 / 4.859 / 4.218 | 3.151 / 6.429 / 7.438 / 5.675 |

(All 17 k are in d245.)

Split at m = 1, k = 120 (M + W + V):

| case | N_U | N_g |
|---|---|---|
| core D | 1.198 + **1.325** (outer wall; slip 1.6) + 0.487 | 6.937 + 0.14 + 0.06 |
| ext D | 4.454 + 0.283 + **2.155** | 8.046 + 0.23 + 0.30 |

- Q₁ = 26.86 core and 57.65 ext is the **analytic** bound. The Riccati Q certificate fails for m ≤ 3 (core) and m ≤ 5 (ext) at CUT = 5; it succeeds for 4–8 and 6–14 respectively. The Riccati e certificate succeeds for m ≤ 12.
- Compared with CUT = 3 (238), the m = 1 values rise: core N_U 2.02 → 3.01, ext N_U 4.05 → 6.89, core N_g 4.30 → 7.14, ext N_g 5.75 → 8.57.

## 2. Lemma 245.1 (k-continuum, rigorous)
Fix m and a cell k ∈ [k_l, k_h], with ρ := 1 − k_l/k_h. In Lemma 238, N ≤ M + W + V.
- M is k-free.
- V is nonincreasing in k: every term of visc() decreases in Ωk. So V(k) ≤ V(k_l).
- The slips ζ_x(0) and ζ_x(X) are k-free.

**Wall solutions.** Let D(k) be the unit-slip solution. Then δD := D(k) − D(k_l) ∈ H²₀, because the Dirichlet and slip data are the same, and it solves

  (λ̄ − νΔ)Δ δD = −(λ̄ − λ̄_l) ΔD(k_l).

Pair this with δD. The imaginary part gives Ωk‖∇δD‖² ≤ Ω(k − k_l)‖∇D_l‖‖∇δD‖. The real part gives ν‖ΔδD‖² ≤ Ω(k − k_l)‖∇D_l‖‖∇δD‖. Hence
  **‖∇δD‖ ≤ ρ‖∇D_l‖,  ‖∇²δD‖ = ‖ΔδD‖ ≤ ρ√(Ωk_h/ν)‖∇D_l‖**,
using the H²₀ identity ‖∇²·‖ = ‖Δ·‖.
- Weighted: ‖w∇δD‖ ≤ w_max‖∇δD‖, with G_MAX for N_g, U_MAX for N_U, and 1 for N₀ and N₁.
- For m ≤ 12, D(k_l) is the exact arb Bessel solution of 238 §2.3.
- For m > 12, lift245 uses the energy lifting of 238 §2.4 with the layer width ℓ **fixed** on the cell. The lifting norms are then k-free, Ê² = Ωk‖∇e‖² + ν‖Δe‖² is increasing in k (take k_h), and Ê/√(Ωk) is decreasing (take k_l). ∎

Cost: the cell sup exceeds the grid value by +2.5 % (core N_U, [120, 125]) and +1.0 % (ext N_U). The wide cells cost more (core N_U: [160, 200] 3.54, [480, 960] 5.33), but they sit at k ≥ 160, where √(K/k) < 0.87.

## 3. The outer-wall layer in the Lemma 225 pairing (Lemma 245.2)
Lemma 225: ‖E(K)‖ ≤ ŷ_S + (T/K)[N̂_U + N̂_g + θ(Λ₁N̂₁ + Λ₁′N̂₀)/K], with **N̂_• = sup_{k≥K, m} √(K/k)·N_•(k, m)**.
- The √(K/k) comes from the a = ½ split: the solution side carries ‖|D|^{1/2}u‖ ≤ K^{−1/2}T, and the adjoint side carries |D|^{−1/2}, i.e. k^{−1/2} per Fourier block. So the block constant only needs to be o(√k), not bounded.
- The core outer wall gives W_U(1, k) ≈ 1.3·(k/120)^{1/4}. This is unbounded in k, so the unweighted 211/226 pairing fails (238 finding 2). In the weighted form, √(K/k)·k^{1/4} = K^{1/2}k^{−1/4} is decreasing, so the sup sits near k = K.

**Lemma 245.2 (rigorous tail k ≥ k_N = 7680).**
- Take the lifting with ℓ = f_ℓ√(ν/(Ωk)) and fixed f_ℓ.
- Every lifting term is at most c·k^{1/4} times a nonincreasing factor:
  - ‖∇e‖² ∝ ℓ;
  - ‖Δe‖ ∝ ℓ^{−1/2}(1 + O(ℓ));
  - Ê² = Ωk‖∇e‖² + ν‖Δe‖², so k^{−1/2}Ê² is nonincreasing;
  - Ê/√(Ωk) is nonincreasing;
  - the layer weights gsup and usup are taken over a shrinking layer, so they are nonincreasing;
  - for the outer wall, r_lo = R − ℓ increases with k.
- Hence W(k) ≤ (k/k_N)^{1/4}W(k_N) for all k ≥ k_N. Since M and V are nonincreasing, N(k) ≤ (k/k_N)^{1/4}N_lift(k_N).
- Therefore sup_{k≥k_N} √(K/k)N(k) ≤ √(K/k_N)·N_lift(k_N). ∎

Values of N_lift(7680), N_U: core D 15.85, ext D 16.20. The lifting is loose (Bessel gives 5.13 at the same k), but ×√(K/7680) = ×0.125 at K = 120 gives 1.98 core, which is below the K-cell value 3.09.
- The tail binds only for K ≳ 480. There x·y ≤ 0.02, so it does not matter.
- It could be tightened by extending the Bessel grid, which would need higher precision.

**bound245 hat:** N̂(K) = max over cells meeting [K, ∞) of √(K/max(k_l, K))·N_cell. With the tail cell included, this is **rigorous in k for m ≥ 1**.

## 4. m = 0 at CUT = 5 (scaled; replace with 244)
The FD ratio CUT5/CUT3 (midk245 0F, hx 1e-3; frozen245 for y_S), per layer, weight and k:

| | N₀ | N₁ | N_g (∞) | N_U (120) | N_U (960) | y_S |
|---|---|---|---|---|---|---|
| core D / pol | 1.092 | 1.096 | 1.093 / 1.096 | 1.097 / 1.096 | 1.097 / 1.097 | **1.0961** (k = 120–7680, hx 5e-4 same) |
| ext D / pol | 1.092 | 1.093 | 1.092 / 1.093 | 1.099 / 1.098 | **1.207 / 1.205** | — |

- ext N_U at CUT = 5 stops decreasing in k (4.60 D at k ≥ 240).
- bound245 multiplies each m = 0 hat (FD z-tables, or the arb226-scaled ARB = 1 values of 233/238) by the matching ratio at the same k, and multiplies ŷ_S by 1.0961.
- **This is a heuristic.** It assumes arb/FD is cut-independent. It will be superseded by 244.

Resulting m = 0 inputs at K = 120 (D, FD): core N_U 3.50, N_g 11.97; ext N_U 4.67, N_g 14.27; ŷ_S 0.282.

## 5. Band table (bound245, CERT = 1, CELL = 1; target 2.0)
| K | 120 | 125 | 127 | 130 | 133 | 134 | 135 | 140 | 141 | 145 | 150 | 160 | 200 | 300 | 960 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| D (i) FD m = 0 | **3.170** | 2.671 | 2.504 | 2.280 | 2.085 | 2.026 | **1.968** | 1.712 | 1.667 | 1.505 | 1.338 | 1.088 | 0.539 | 0.193 | 0.0195 |
| D (ii) arb-scaled m = 0 | **3.734** | 3.148 | 2.951 | 2.688 | 2.458 | 2.387 | 2.320 | 2.017 | **1.965** | 1.774 | 1.572 | 1.257 | 0.624 | 0.215 | 0.0212 |
| B (i) pol_k16 | **1.433** | 1.222 | | 1.054 | | 0.945 | 0.919 | 0.807 | | 0.716 | 0.643 | 0.530 | 0.275 | 0.108 | 0.0127 |
| B (ii) arb | **1.728** | 1.474 | | 1.273 | | 1.140 | 1.110 | 0.973 | | 0.863 | 0.771 | 0.626 | 0.326 | 0.120 | 0.0138 |
| 238 (CUT = 3), D (i) / (ii) | 2.366 / 3.116 | 1.995 / 2.627 | | 1.704 / 2.243 | | 1.514 / 1.992 | | 1.278 / 1.682 | | | | 0.795 / 1.046 | | 0.133 / 0.174 | 0.0127 / 0.0164 |

- Target 2.5: D (i) is reached at K ≥ 128 and D (ii) at K ≥ 133.
- Composition, D (i), K = 120:
  - y = 0.282 + 0.0886·(3.50 + 11.97 + …) = 1.668;
  - x = 0.0886·(**6.96** [m = 1] + 14.27 + …) = 1.901.
- In ext, m = 1 N_U replaces the m = 0 value 4.67. With the m = 0 value in its place, x would be 1.70 and x·y = 2.83. So the m ≥ 1 cost at K = 120 is +0.35 in x·y. The rest of the rise from 2.366 comes from m = 0 ×1.09–1.10 and y_S ×1.096.
- The B band closes at K = 120 under both m = 0 variants. B uses pol_k16 weights, which are a stand-in (s2_k16 / R200 per-cell data is POD).

## 6. What remains (honest)
1. **m = 0 at CUT = 5 (doc 244).** Rows (i)/(ii) use scaled m = 0: **HEURISTIC**. If 244's arb values exceed the scaled ones, the thresholds move up.
2. **Band bottom for D: OPEN** on K ∈ [120, 134] (FD m = 0) and [120, 140] (arb-scaled). With CUT = 3 it was [120, 124] / [120, 133], so the C² cut costs about 7–10 in K.
3. **Tightening that would pay (not done):**
   - (a) **ext V_U = 2.155** at m = 1. It comes from the global ‖∇u‖ ≤ U_f/ν in Lemma M form. A local energy estimate on S, or folding the viscous part into the exact Bessel solve (as W), would bring ext m = 1 N_U toward M + W ≈ 4.7, below m = 0. That returns x·y(D, 120) to ≈ 2.83.
   - (b) Riccati Q for m ≤ 3/5 at CUT = 5. The analytic Q is used (core Q₁ 26.86; the M_U share is ≈ 1.1 of 3.01).
   - (c) Bessel grid beyond 7680 for the tail (only relevant for K ≳ 480).
4. **Stand-ins as in 238:**
   - far weights r > 100;
   - D zones and us_3zone;
   - json cell sups taken as given;
   - Ω_lo = 0.4355;
   - s2_k16 weights (POD);
   - g_sym and Λ₁, Λ₁′ are pol_k16 values.
5. m ≥ 1 y_S is still not redone at CUT = 5. 216 FD gives ≤ 5·10⁻³ at CUT = 3; the same ×1.1 is expected.

Reproduce:
```
cd /root/cyl/prod/final_proof/scripts; KS="120 125 130 135 140 145 150 155 160 200 240 300 480 960 1920 3840 7680"; O=$SP/d245
CUT=5 LAY=core|ext WS=D|pol python3 arb238.py $KS > $O/{lay}_{ws}.txt        # 4-6 min each
CUT=5 LAY=core|ext WS=D|pol python3 lift245.py $KS > $O/cell_{lay}_{ws}.txt  # ~2.5 min each
CERT=1 [ARB=1] [CELL=0] python3 bound245.py D|B 120 125 ...
```
For 244: replace `cutrat()` / `hat0` in bound245.py with the 244 CUT = 5 m = 0 tables, set YSR = 1, and rerun.

## Referee 244/245/246 (hostile; same section appended to all three docs)
Reruns (OMP=1): `LAY=core CUT=5 NG=200 arb244.py 120` → N₀ ≤ 4.22698, N₁ ≤ 11.7558, N_g ≤ 6.29215, N_U ≤ 3.94337, 4.5 s ✓ (matches §2). `ARB=1 CERT=1 bound244.py B 120` → x·y 1.8580, y 1.1801, x 1.5745, margins ×1.043 (2.0) / ×1.180 (2.5) ✓. `eell246.py` → tcrit 19.49/19.02/17.73/**13.88**/1.01 ✓. sympy: ∫s′² = 10/7, ∫s″² = 120/7, sup s′ = 15/8, s‴(0) = s‴(1) = 60 ✓.

**244.**
- Lemma 244.1 CHECKED. In log variable Δχ = −s″(τ)/(L²t²), so [Δχ]_{r_i} ∝ s″(0), s″(1) = 0 for the smootherstep; (Δχ)′ ∈ L^∞ with bounded jumps (s‴ = 60 on both sides of each end, 0 outside: jump +60 in, not "∓60" — cosmetic). F₁ ∈ L² via ψ ∈ L^∞(S). Minimal-condition remark correct. **PROVED.**
- m = 0 grid constants: **CLOSED (rigorous)** at the 10 k; k = 1500 missing but covered by §3 cover. ✓
- k244 reuse of 239: the Olver lemmas live on (1, r₁), cut-independent; only NINF/cut constants change, reproduced to all digits. Accepted **CLOSED under H1–H4** (same hypotheses as 239).
- Typo: §4 "N_g ×1.66/1.49, N_U ×1.49/1.70" — the run prints ratios N_g 1.492, N_U 1.704. Fix text.
- Band B 1.858 / ×1.043: **REDUCED**, and thin. y_S is still a C¹-cut number (infinite-regular-part issue of Ref 238). 245's FD ratio ×1.0961 gives y_S ≈ 0.282 → x·y ≈ 1.90 (additive in y, my estimate); the Lemma K cover with N0MAX 3.8546 → 4.2361 adds more, unquantified. Tolerance 0.347 probably survives, but **B is not closed until y_S is rerun at CUT = 5**.
- Model D 3.985, 2.0 at K ≥ 143: m = 0 still 233-heuristic scaled; **OPEN [120,142]**.
- Inconsistency: 244's D uses a partial d244 m ≥ 1 grid (IND beyond it) while 245 has the full 17-k CUT = 5 grid plus rigorous lift245 cells. Use d245 + cells.

**245.**
- Lemma 245.1 CHECKED (pairing gives ‖∇δD‖ ≤ ((k−k_l)/k)‖∇D_l‖ ≤ ρ‖∇D_l‖, ‖ΔδD‖ ≤ ρ√(Ωk_h/ν)‖∇D_l‖), provided λ = iΩk (no real part) and slip data k-free, as stated. Lemma 245.2 / √(K/k) absorption of k^{1/4}: logic sound; accepted.
- §4/§5 m = 0 are **superseded**. Consistent verdict with 244 certified m = 0: **B: x·y(120) = 1.858 (REDUCED: y_S, pol m ≥ 1 heuristic). D: 3.985, 2.0 reached only at K ≥ 143 (OPEN [120,142], m = 0 D-scaling heuristic).** 245's 1.433/1.728 (B) and 3.170/3.734 (D) are withdrawn.
- "New binding term ext m = 1 N_U = 6.96": true only against FD m = 0 (4.67). Against certified m = 0 ext N_U (9.74 B cover) m = 1 is **not binding**; the binding term is the ext m = 0 S-local N_U (×2.27 over FD). V_U tightening is therefore second-order; 226 §5.3 local Bessel solve is the lever.
- 244's Q fix supersedes 245's analytic Q₁ (core m ≥ 1 N_U 3.010 → 2.658).

**246.**
- Normalisation finding (loss in ‖q‖_e, not |q|): supported by §3 on the stand-in (2D abs 1.5–2.8×, SR 30–70× below 227). **IND**, N not converged.
- Lemma SR CHECKED (Young per slice, m(t), Φ₀ exact). Inputs L_k uncertified → **REDUCED/POD** as stated.
- Kármán flux: checked g₂ = 2Re Σ ω̄_j u_{jx} is odd in y for every j (ω_j parity (−1)^{j+1}, u_{jx} parity (−1)^j) ✓. F_tr − D → Q routing consistent with 218/234. **CLOSED given symmetry (POD assert).**
- **t reconciliation — the doc conflates two quantities.** t = D_τ/D̂ ≈ 31.1 is 218's IND ratio for the *solution* f on the ring r ∈ [20,40] (N384, R = 100). 237's δ_τ^q = ‖(D_p+2)q‖_e/‖q‖_e ≈ 1.4–2.8 is the *source* multiplier on x ≥ R+10 (the [R,R+10] layer reaches 3.9e3). Neither is the Neumann t at R₀ = 200; δ_τ^q bounds only the data-part contribution to D_τ, not the trace part, which 246 §0.4 itself says dominates. So "margin ×5–10 in t" is **unsupported**. Neumann: **REDUCED, t at R₀ = 200 OPEN (POD: dp_ext + a D_τ/D̂ row on the orbit)**; RS threshold 13.9 is IND-input.
