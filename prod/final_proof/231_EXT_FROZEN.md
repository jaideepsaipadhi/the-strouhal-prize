# 231. E_{e→c} with the true time-dependent exterior coefficients: the frozen-field flag of 222 §1.4(ii)

Inputs: 105 (X, B_w, Lemma 105-E, E_ce/E_ee rows), 209 §1 (G3, Lemma W, Steps 1_w/3_w/4_w) + Referee, 214 §4 (Lemma T, whole-plane
ext Lemma P), 222 §1.4(ii), §2 + Referee, 223 §1–2 (Oseenlet sups), ledger v52b (R = 200 orbit s1_k16 certified sups).
New script: `scripts/sweep231.py` (sweep222 with per-case coefficient constants + the B_w term; 9 s, 1 thread).
Run: `OMP_NUM_THREADS=1 python3 sweep231.py 0.4355`. Core block E_c unchanged from 222 (pol_k16). Ω = Ω_lo = 0.4355.

## 0. Verdict
| item | status |
|---|---|
| 1. Model vs true operator | **STATED** (§1). The 222 ext row is not a bound for any whole-plane operator: it feeds pol_k16 sups over D = [1, 100] into energy identities for a field that lives on R² |
| 2a. True operator chosen: X_A = G3 tail inverse of L_{U♭}, U♭ = orbit U on r ≥ 1, 0 on r < 1 | **PROVED admissible** (§2.1): U♭ div-free, W^{1,∞}, so Steps 1_w/3_w hold verbatim on R²; B_w ≡ 0 on r ≥ 1 ⇒ the E_ce B_w term and the tail part of E_ee **vanish** |
| 2b. Lemma W′ (pointwise Schur: Λ = sup_x Σ\|j\|\|V_j(x)\|, regional max, not sum) | **PROVED** (§2.2) |
| 2c. Constants of U♭ (max over [1,100], [100,200], r ≥ 200) | **REDUCED**: [1,100] U∞ 1.43, g_f 8.5798, g_sym 4.2924 and [100,200] all rows certified (164 label, IND orbit s1_k16); Λ₁/Λ₁′ on [1,100] for s1_k16 **not measured** → pol_k16 1.7767/3.194 stand-in; r ≥ 200: Oseenlet CLOSED + w_A REDUCED + street **OPEN (symbolic S1–S3)** |
| 3. Exterior threshold, true coefficients (case A) | **x·y ≤ 2.5 for K ≥ 4.118·10⁵ (W2) / 6.380·10⁵ (W0); ≤ 2.0 for K ≥ 6.261·10⁵ / 9.765·10⁵.** Shift vs 222 model: ×1.002. **REDUCED** (float/IND evaluation, S1–S3, Λ stand-in, Π₂-leakage, pol_k16 core) |
| 3′. 105-literal X (Oseen about e₁) + B_w in E_ce (case B) | K ≥ 8.87·10⁵ (W2) / 1.31·10⁶ (W0); needs only [1,100] sups; but leaves E_ee (w_ee, FAILS 105 §5.5) — **not adopted** |
| Frozen-field flag 222 §1.4(ii) | **RESOLVED in structure** (no frozen/mean step anywhere: G3 is time-dependent); numbers **REDUCED** to the list in §4 |

## 1. Model and true operator (item 1)
**Model M (what 209 g3_209 ext and 222 sweep222 ext evaluate).** Steps 1_w/3_w for L_M u = Q[Ω∂_τu + (U·∇)u + (u·∇)U − νΔu + ∇p]
with the constants
  U∞ = 1.3895, g_f = 8.2634, g_sym = 4.1304, Λ₁ = 1.7767, Λ₁′ = 3.194  (pol_k16, sup over τ and x ∈ [1, 100]),
then Step 4_w on S₂ = [20, 24] with the whole-plane Lemma P/T (α 10.28, β̂ 5.72). The companion float x-block (y_direct2) uses the
**frozen** mean field L_w = e₁ + ∇^⊥(χ_w(ψ̄ − r sinθ)) (stream blend on [ρ_a, ρ_b] = [28.9, 34.7]), time-independent.
Defects: (i) X is a whole-plane operator, the constants are sups over r ≤ 100 only; (ii) y_direct2's field is the time mean; (iii) in 105
X is Oseen about e₁, which is **neither** of these.

**True operators (two admissible parametrix choices, both exact identities in 105's algebra):**
| | exterior operator on the tail \|k\| ≥ K | B_w := L − L_X on r ≥ ρ₀ | coefficient sups needed |
|---|---|---|---|
| A (adopted) | L_A = Q[Ω∂_τ + (U♭·∇) + (·∇)U♭ − νΔ + ∇p] on R², U♭ = U (r ≥ 1), 0 (r < 1), U = the time-periodic base flow on the whole exterior (orbit on [1, 200], far-wake extension beyond) | **≡ 0** | U♭ on all of R²: [1,100], [100,200], r ≥ 200 |
| B (105 literal) | L_ext = Q[Ω∂_τ + ∂₁ − νΔ + ∇p] (U = e₁) | ((U − e₁)·∇) + (·∇)U | U − e₁, ∇U on [ρ₀, ρ_b] (E_ce) and on r ≥ ρ_a (E_ee) |
A blend e₁ + χ_w(U − e₁) (velocity blend) is **not admissible** for Step 3: div ≠ 0 on the blend, and (div U_w)u is not bounded in
Ḣ⁻¹(R²) (constants are in the Ḣ¹ closure in 2-D). A stream-function blend is admissible but costs sup\|ψ − r sinθ − c\| on [ρ_a, ρ_b]
(uncertified; crude path bound ≈ 265). U♭ avoids both: U\|_{r=1} = 0 (no-slip) ⇒ U♭ ∈ W^{1,∞}(R²), div U♭ = 0 in 𝒟′ (normal trace continuous).

## 2. The perturbation (item 2)
### 2.1 G3 for L_A on R²
209 §1 Steps 1_w, 3_w go through with D → R² and the Dirichlet Stokes inverse → whole-plane Stokes inverse (214 §4 already runs Step 3
whole-plane): transport skew (div U♭ = 0, no boundary), Re⟨(w·∇)U♭, w⟩ ≤ g_sym‖w‖², ‖(u·∇)U♭‖₋₁ ≤ U∞‖u‖ (div u = 0), Lemma W for
the τ-conjugations. U♭ is only Lipschitz across r = 1: every step uses sup\|U♭\|, sup\|∇U♭\| only, so W^{1,∞} suffices. The Q-projection
leakage (tail ↔ \|k\| < K through j) is the same object as in 209's Ê — unchanged status.
**Perturbation form.** L_A = L_M + (L_A − L_M); since G3 is a sup-coefficient energy argument, the difference enters exactly as the
change of the five constants from the model's to U♭'s (no Neumann series needed; an additive Neumann treatment is strictly worse):
  ΔU∞ = 1.43 − 1.3895, Δg_f = 0.316, Δg_sym = 0.162, ΔΛ₁ = ΔΛ₁′ = 0 (stand-in, §2.3) — provided S1–S3 below.

### 2.2 Lemma W′ (regional max)
For V = Σ_{\|j\|≤J} V_j(x)e^{ijτ} and 0 ≤ a ≤ 2: ‖Q\|D\|^{±a}V\|D\|^{∓a}Q − QVQ‖ ≤ θ_a K^{−1} sup_x Σ_{j≠0}\|j\|\|V_j(x)\|.
*Proof.* The operator acts pointwise in x; for fixed x its (k, k−j) entry is ≤ θ_a\|j\|K^{−1}\|V_j(x)\| (209 MVT). Schur (row and column
sums equal) gives ‖T(x)‖_{ℓ²_k} ≤ θ_aK^{−1}Σ_j\|j\|\|V_j(x)\|; then ‖Tu‖² = ∫‖T(x)u(·,x)‖²dx. ∎
Hence Λ₁(U♭) ≤ max over regions of the regional Λ₁ (each regional Wiener Λ bounds sup_{x∈region}Σ\|j\|\|U_j(x)\|), not their sum.
**Infinite bandwidth (street beyond 200).** If U has harmonics \|j\| > J, the same proof with the MVT on [1, 1 + \|j\|/K] gives
θ_a(j) = a(1 + \|j\|/K)^{a+1}: condition **S3**: Σ_j \|j\|(1 + \|j\|/K)² sup_{r≥200}\|U_j\| < ∞ (and ≤ the Λ₁ used), i.e. street
harmonics decaying faster than \|j\|^{−4} uniformly in x (a ≤ 1 in Steps 1/3).

### 2.3 Constants of U♭
| region | U∞ | g_f / g_sym | Λ₁ / Λ₁′ | source / status |
|---|---|---|---|---|
| r < 1 | 0 | 0 | 0 | exact |
| [1, 100] | **1.43** | **8.5798** (wall cell [1, 1.004]) / **4.2924**; ≤ 2.5508 / 1.2248 for r ≥ 1.323 | 1.7767 / 3.194 | U, g: CERTIFIED (164 label, orbit s1_k16 IND). Λ: **pol_k16 stand-in** — s1_k16 [1,100] Λ not run (usup209 stopped at 100 range flag, ledger v52a) |
| [100, 200] | 1.138 | 0.0890 / 0.0461 | 0.175 / 0.116 (Λ₀ 0.174, Λ₀′ 0.115; G_ω 0.143) | CERTIFIED (same label) |
| r ≥ 200, mean | 1.00217 + sup\|w_A\| | 0.02704 + sup\|∇w_A\| | 0 | Oseenlet CLOSED (223, D = 1.3635; 1.00232/0.02887 at D = 1.4557); w_A REDUCED, ∇w_A OPEN |
| r ≥ 200, street k ≠ 0 | + Λ₀^s | + Λ₀′^s | Λ₁^s / Λ₁′^s | **OPEN** (separate agent) — symbolic |
| **U♭ (max)** | **1.43** | **8.5798 / 4.2924** | **1.7767 / 3.194** | valid under S1–S2 |
Conditions for the max row to hold (the r ≥ 200 row must not exceed it):
- **S1:** sup\|w_A\| + Λ₀^s ≤ 0.4278 (U∞);  sup\|∇w_A\| + Λ₀′^s ≤ 1.1978 for g_sym ≤ 1.2248 away from the wall (the wall max 4.29/8.58 is not
  at stake unless ≥ 4.26 / 8.55).
- **S2:** Λ₁^s ≤ 1.7767, Λ₁′^s ≤ 3.194 (the stand-in values).
- **S3:** harmonic decay as in §2.2.
Sensitivity (sweep231): violating S2 (Λ₁^s = 3 or 10, Λ₁′^s = 1.8Λ₁^s) moves **nothing** at the threshold (θΛ/K ≤ 1e-4 at K ≈ 4·10⁵;
+8 % in E at K = 120 for Λ₁^s = 10); violating S1 by +0.5 in U∞ moves the W0 threshold 6.38 → 6.50·10⁵ (+2 %). **So the threshold is
insensitive to the street; only its finiteness (S1–S3 as qualitative statements: sup_{r≥200}\|U\|, \|∇U\| < ∞, S3) is load-bearing.**
The ring sups in T3 (S₂ = [20, 24]) are those of U (true L in [L, χ₂]): g_S(S₂), G_ω(S₂) for s1_k16 not run → pol_k16 0.5521 / 1.1731
stand-in; conservative variant A2 uses g_S = 2.5508 (certified, r ≥ 1.323): no change at threshold.

### 2.4 Case B (for comparison)
X = Oseen about e₁: U∞ = 1, g = Λ = 0 in Steps 1/3. E_ce gains T4 = ‖χ₂B_wu₂1_{r<ρ_b}‖_{Y_c} ≤ Λ_A(sup\|U − e₁\|·K^{−1/2}Y + g·T/K),
Λ_A² = [r²(2log r − 1)/4]_{20}^{34.7} (log-Poincaré, v(1) = 0 — core test space, 222 §1.2), Λ_A = 36.54; sup\|U − e₁\| ≤ 1.43 + 1 = 2.43,
g ≤ 2.5508 (certified). T4 is 68 % of E at K = 120 and 33 % at 10⁶. B also leaves E_ee = χ₂B_wu₂1_{r≥ρ_a} (w_ee ≈ 20–30, FAILS as a
perturbation, 105 §5.5) — which is exactly what A removes at \|k\| ≥ K.

## 3. Resweep (item 3) — sweep231.py (per unit B; x·y = ‖E_c‖(W2)·‖E_{e→c}‖)
| K | 120 | 960 | 7680 | 1.23e5 | 1e6 | 1e7 |
|---|---|---|---|---|---|---|
| M (222 model) ‖E_{e→c}‖ | 107.6 | 17.60 | 6.648 | 2.742 | 1.557 | 0.8622 |
| **A (U♭, true)** | **114.5** | **17.94** | **6.697** | **2.748** | **1.558** | **0.8624** |
| A2 (ring conservative) | 115.7 | 17.99 | 6.702 | 2.748 | 1.558 | 0.8624 |
| B (Oseen e₁ + T4) | 160.9 | 43.22 | 15.42 | 4.912 | 2.318 | 1.103 |
| **x·y, A** | 8153 | 208 | 28.9 | 4.86 | **1.56** | 0.479 |

| thresholds | x·y ≤ 2.5 (W2 / W0) | x·y ≤ 2.0 (W2 / W0) |
|---|---|---|
| M (222, reproduced) | 4.110·10⁵ / 6.370·10⁵ | 6.251·10⁵ / 9.752·10⁵ |
| **A (true coefficients)** | **4.118·10⁵ / 6.380·10⁵** | **6.261·10⁵ / 9.765·10⁵** |
| A2 | 4.118·10⁵ / 6.380·10⁵ | 6.261·10⁵ / 9.765·10⁵ |
| A, street Λ₁^s = 10 | 4.118·10⁵ / 6.380·10⁵ | same |
| A, street U∞ + 0.5 | 4.212·10⁵ / 6.500·10⁵ | 6.379·10⁵ / 9.915·10⁵ |
| B | 8.868·10⁵ / 1.311·10⁶ | 1.287·10⁶ / 1.914·10⁶ |
- x·y monotone decreasing on [K*, 10⁹] (200 pts) in every case; beyond, 222's fixed-δ₀ power argument applies unchanged.
- Why the true coefficients cost nothing at K*: T1 dominates (≥ 99.8 %) and the coefficients enter T1 only through U₁ = U∞ + θ₁Λ₁/K in
  P (Step 3) and Ω − g_f/K; at K ~ 4·10⁵ the g/K, Λ/K pieces are ≤ 2·10⁻⁵ and U∞ 1.3895 → 1.43 enters as K^{−3/4}·U∞ inside X ≪ the
  ν-part. At K = 120 the change is +6.4 %.
- Core block: still pol_k16 (222). With the consistent s1_k16 core constants the core also moves (U∞ 1.43, g 8.58); not re-swept here
  (core S₁ ring sups for s1_k16 not available); same insensitivity expected at K* (same T1-dominance). IND.

## 4. Status summary
- Model/true operator: **STATED**. True exterior tail operator = L_{U♭} (A); frozen/mean field no longer used anywhere in the ext chain.
- G3 on R² for U♭, Lemma W′ (regional max, infinite-bandwidth extension under S3): **PROVED**. B_w ≡ 0 on r ≥ 1 in A ⇒ E_ce's B_w term
  and E_ee's tail part vanish (**PROVED**, algebra of 105 with L_X = L_A).
- Constants of U♭: **REDUCED** — [1,100] U∞/g and all [100,200] rows certified (164 label; orbit s1_k16 is IND: St/Cd outside the 00
  window, k1 under-resolved, ledger v52a/b); Λ₁/Λ₁′ [1,100] and S₂ ring sups for s1_k16: **POD** (`cd scripts; GAL_R=200 OMP_NUM_THREADS=1
  ORBIT=<R200.npz> python3 usup209.py 1 100` and `... usup209.py 20 24`); r ≥ 200: Oseenlet CLOSED, w_A REDUCED, ∇w_A OPEN, street
  **OPEN** — but only finiteness (S1–S3) is load-bearing; the numerical threshold is insensitive (§2.3).
- Exterior threshold with true coefficients: **x·y ≤ 2.5 for K ≥ 4.118·10⁵ (W2) / 6.380·10⁵ (W0)** — **REDUCED** (float δ₀-grid/bisection
  IND as 222; S1–S3; Λ stand-in; Π₂-leakage (222 §1.4(i)) OPEN; production orbit POD).
- Case B (105-literal X) is valid for E_ce with [1,100] sups only (K* 8.87·10⁵ / 1.31·10⁶) but inherits the failing E_ee; not adopted.
  Adopting A changes the parametrix's exterior operator on \|k\| ≥ K (105 text not edited here): below K, X stays 105's Oseen-e₁ inverse,
  and the split at K is the same Q-leakage object as 209's Ê.
- Items 9/11: **OPEN** on 120 ≤ K < K* (unchanged).

## Referee 225/226/230/231
(hostile; spot-reruns 2026-09-30, OMP=1: bound225 A/B 120, bound226, sweep230 c₁ ∈ {1.3415, 5.8239}, sweep231, leak230_m0 D/N, leak230_exact m=0,1,2. All reproduce the printed numbers to the digits shown.)

**225.**
- Lemma 225: accepted. ‖|D|^{1/2}u‖ ≤ K^{−1/2}‖|D|u‖ is trivial on |k| ≥ K. Parseval is per (k,m) because Ū and G are radial τ-independent majorants. The a = ½ weight turns N₁^M ∝ √k into k⁰, so the m-tail is uniform in k. The θ-term (0.10 core / 0.19 ext) reruns. It rests on Lemma W at a = ½ (216) and on the majorant form of 211; nothing new is hidden.
- m₀ values rerun: A 181/336 and 7/10; B 212/434 and 16/19.
- Resolution caveat: the doc understates it. The m ≥ 1 sweep is **not a bound**. It is subsampled, not hx-converged (+23–49 %), and has no m-monotonicity proof. "≤ 0.7/2.2 via the Lemma M ν-ceiling" is a heuristic. Status is IND, correctly labelled. The ext margin ×1.7–2 is thin for an unconverged quantity.
- Lemma K: accepted as algebra, but it needs (i) A self-adjoint and ≥ 0 (true only for the frozen *Stokes* 0F operator, which is how it is used here) and (ii) rigorous grid N₀ and N₁. 226 now supplies these at 11 k values, not on the 1.001 grid. So the y_S cover is still IND in N₀.
- 3-zone model: **yes, it is the right conservative reading**. With certified data {g ≤ 8.58 everywhere, ≤ 2.55 for r ≥ 1.323}, charging 8.58 on [1, 1.323] is the only admissible majorant. Since N_g is PSD-monotone in the weights, it is a valid upper bound. Model C is not evidence.
- What the per-cell R200 file must show: a certified per-cell sup g_c with N_g(∞) small enough that x·y ≤ 2 at K = 120, holding N_U, T/K and y_S fixed.
  - With FD N_U (3.37/4.48): N_g core ≲ 9.0, so the profile must drop below ≈ 4 by r ≈ 1.15.
  - **With the arb N_U of 226 (scaled): N_g core ≲ 6.5.** That is within 5 % of pol_k16 scaled by 8.58/8.26 (6.37), so it is tight.

**226.**
- Lemma 226: the structure is checked. The covariance const c + L·min is Brownian plus constant; the monotonicity of the Gram in c makes k = ∞ an upper bound. The rank-one w₁ reproduces FD N₁ to 4 digits, which is strong independent evidence.
- The Legendre tail 0.0162√β is correct: (3 + √12)/399 = 0.01619.
- LDLᵀ certification: not re-run, owing to the time limit.
- Weak points:
  - c(k) ≤ c(∞) between grid points is IND.
  - F₁ for N₁ and N_U is O(1) (crude).
  - The ext far weights are stand-ins.
  - bound226 **omits the θ-term and the Lemma K cover** (it uses y_S 0.2530, not 0.2572) and uses 211's unweighted pairing. Under Lemma 225's framework, B with arb constants gives **x·y ≈ 1.43** (my recomputation), not 1.399.
- **Reconciliation: 225 and 226 do not conflict.** 226 = pol_k16 weights (model B) with arb m = 0 constants. 225's failure is model A. Combined numbers (A and C use arb constants scaled by the FD model ratios, which is heuristic):

| weights | x·y at K = 120 | verdict |
|---|---|---|
| (a) pol_k16, arb | 1.43 | passes 2.0 (×≈1.2) |
| C, arb | 1.69 | illustrative only |
| (b) R200 3-zone, arb | **≈ 4.0** | **FAILS**: 2.48 at 134, 1.90 at 145, 1.35 at 160, so ≤ 2.0 needs K ≳ 143 |

  So with rigorous N_U, the 3-zone failure band widens from K ≤ 133 to about K ≤ 143. The lossy ext N_U (7.83 vs 3.84 FD) is now as important as the g profile. Recovering it (226 §5.3, local Bessel solve on S) is worth about as much as the per-cell file.

**230.**
- Rank-one structure: accepted.
- **New flag.** leak230_exact.py run at m = 0 (stream variables, η(R₂) = 0, which pins the flux, i.e. 0Z) gives κ₀ 0.1669, ‖Π₂‖ 5.32, **‖Π₁‖ 5.52**, against 1.3415 from leak230_m0 (0F velocity). So c₁ depends entirely on the m = 0 edge and flux convention.
- 1.342 is justified **only if** the ext test space V(D₂) is 0F (net flux free). The doc asserts this, but it must be checked against 222 §1.2 and 105's Y_c.
- Under 0Z the correct c₁ is ≈ 5.52. That is close to the rigorous general c_χ = 5.824, and gives K* ~ 1.1·10⁷ / 1.8·10⁷.
- No c₁ is certified: 1.342 is FD (IND), and 2.50/2.63 is float quadrature.
- Honest current choice: **c₁ = 5.824 (the only rigorous value, K* 1.24·10⁷ / 1.98·10⁷)**. Use 1.342 only once the 0F reading is confirmed and the 2×2 m = 0 problem is arb-bracketed.

**231.**
- U♭: accepted. No-slip gives U|_{r=1} = 0, so U♭ is continuous and piecewise W^{1,∞}, hence globally Lipschitz. Div-free in 𝒟′ holds because the normal trace (0 on both sides) is continuous. Steps 1_w and 3_w need only sup|U| and sup|∇U|.
- Lemma W′ (pointwise Schur, regional max): correct.
- B_w ≡ 0: correct as algebra for L_X := L_A on |k| ≥ K. The cost moves into the K-split Q-leakage (209 Ê) and the change of parametrix, which 105's text does not yet state.
- **Cross-check with 230:** since B_w ≡ 0, the E_ce output is the ring part only, so 230's S₂-specific c₁ (not c_χ) is the relevant one. But 231's thresholds (4.12·10⁵ / 6.38·10⁵) **exclude the leakage**. Combined, they are ≈ 7.2·10⁵ / 1.12·10⁶ (c₁ 1.342, 0F) or ≈ 1.24·10⁷ / 1.98·10⁷ (c_χ).
- The Λ₁ stand-in and S1–S3 insensitivity reruns.

**Verdicts:**
- 225: Lemma 225 PROVED. Band (3-zone) OPEN for K ≲ 143 with arb constants.
- 226: CLOSED (rigorous) at grid points. Band x·y ≈ 1.43 is pol_k16 only.
- 230: REDUCED, with c₁ open pending the edge convention.
- 231: REDUCED; its threshold must carry the c₁ factor.
