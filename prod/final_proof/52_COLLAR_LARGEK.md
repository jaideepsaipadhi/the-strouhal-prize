# 52 — The 𝓜¹ collar at large k, and the e-block under the energy route (D1 = E)

2026-09-28. Closes REFEREE_LOG "2026-09-28 referee of 41, 43", required correction 5 (collar E_H at k ≈ 1e3, direct), and answers 47's question of whether the large-k collar still enters.
Inputs: 41 (functional, kernel, path lemma), 43 (§2.4 region-wise min, §3.3 CZ entries), 47 §1/§6 (energy tail, GP-E, K_E), REFEREE_LOG (41, 43; 47 C9). 02 NOT edited.
Parameters: ν = 2/65, Ω = 0.42 (worst), α = ¾, drift e₁.
Labels: PROVED / INDICATIVE / OPEN. **No number here is COMPUTED-RIGOROUS.**

## 0. Status table

| # | claim | result | status |
|---|---|---|---|
| 0 | Relevant k-range under D1 = E | The Hölder e-slot lives on D (weight ϖ⁰ up to r = 100; the collar is the wall collar of 31, inside D). Under GP-E (47 §6 ii) every harmonic \|k\| ≥ K_E is in the energy time tail on all of D, so the e-slot (and with it the collar) enters **only for 26 ≤ \|k\| < K_E**. With K_E ≈ 60–190 (INDICATIVE, 47 C9), **the relevant range is k ∈ [26, 190]**; margin case K_E = 300 (= sup K_GP) also covered. The large-k collar (k ≳ 300) is **moot under GP-E**; it matters only in the fallback (level-3 tail, 47 §6 i, sup-GP time tail kept = current X). | PROVED (reading of 47 §1, §6, 18 §2), conditional on GP-E being adopted |
| 1 | Direct 𝓜¹ collar E_H (half-plane, worst β) | **k = 26: 1205, 100: 1950, 200: 3402, 300: 4781**; beyond: 1000: 1.33e4, 3000: 3.44e4, 1e4: 9.78e4, 3e4: 2.56e5 | INDICATIVE (float, converged §2) |
| 1′ | Sure circle form C_cmp·Γ^{hp,\|z\|≤2} + T₂ | k = 200: **3702** (C_cmp 1.0706, T₂ 143.0); k = 300: **5174** (1.0708, 142.5); json keeps 5310 at 300 (earlier, larger; conservative) | INDICATIVE |
| 2 | Growth rate | **E_H(k) = Θ(k^{(1+α)/2}) = Θ(k^{7/8})**, not ≤ k^{0.75}. Leading term C∞·\|k\|ℓ_k^{1−α}/ν, ℓ_k = √(ν/kΩ). Numerically E_H/k^{7/8} = 34.7, 33.2, 32.5, 31.6, 31.2, 30.9, 30.9 (k = 100 … 3e4), and the drift-free S model gives 31.8, 31.1, 30.76, 30.70 (k = 300, 3e3, 1e5, 1e6): **monotone decreasing to ≈ 30.7.** | rate: PROVED-with-sketch (§3); constant INDICATIVE |
| 3 | **43's condition "E_H ≤ 2.0e3·(k/100)^{0.75}" is FALSE** beyond k ≈ 300 (e.g. 1.33e4 vs 1.1e4 at k = 1e3; 2.56e5 vs 7.5e4 at 3e4) | — | INDICATIVE |
| 4 | Fallback e-block (current X, all k) with the direct collar | **1568–1573, θ = 0.086–0.087**, worst k ≈ 1.3e3–1.4e3 (the crossover moved down from 43's 1e3–4e4). 43's 1.56e3 is **replaced by 1.57e3**; the floor 1.49e3 is unchanged. The failure of the k^{0.75} condition costs only +1%, because above the crossover the CZ route is used. | INDICATIVE |
| 5 | **e-block, energy route** (Hölder e-slot on 26 ≤ k < K_E, own θ) | **K_E ≤ 100: 277–297 (θ 0.062–0.067, worst k = 26); K_E = 190: 290–300 (θ 0.061–0.064); K_E = 300: 335–349 (θ 0.052–0.055)** (range = half-plane … sure collar) | INDICATIVE |
| 5′ | Same, θ held at 0.087 (wall Hölder entries unchanged) | K_E ≤ 100: **302 / 338**; K_E = 190: **368 / 394** (worst k = 190, collar-bound); K_E = 300: 496 / 542 | INDICATIVE |
| 6 | Recommended adoption | **e-block = 3.94e2 at θ = 0.087 (K_E ≤ 190, sure collar).** Keeping θ avoids 43 #9's ×1.3–1.5 on the wall Hölder-datum entries and the b row (100/θ); the extra over the θ-optimum (~300) is < 1e2 and far below the wall block. If GP-E fails: **1.57e3**. | INDICATIVE |

**One line.** Under the energy route, the collar enters only for k < K_E ≈ 60–190, where it is now computed directly (k = 26, 100, 200, 300); the e-block is **≈ 3.9e2 at θ = 0.087** (≈ 3.0e2 at the θ-optimum). The large-k collar grows like k^{7/8} (proved rate), which falsifies 43's k^{0.75} proviso but only moves the fallback (current-X) e-block from 1.56e3 to 1.57e3.

---

## 1. k-range under D1 = E [PROVED, conditional]
- 18 §2: the k ≠ 0 e-slot is Σρ^{|k|}|k|(sup W|u_k| + θ_H[Wu_k]_α) with weight ϖ⁰ on D, r ≤ 100. The collar of 31/41 is the wall collar (ϖ < 1) of D.
- 47 §1: the sup slots are restricted to J ⊕ exterior ⊕ collar ⊕ time tail. 47 §6 ii (GP-E): for |k| ≥ K_E the tail is coercive on all of D in the energy norm, and "the sup-GP rows leave D entirely". So for |k| ≥ K_E there is no Hölder e-slot on D, hence no collar functional.
- Therefore e-block = sup over 26 ≤ |k| < K_E only, and 43's k → ∞ floor (Prop 2.5) disappears (this is exactly 43's option B with K_max = K_E − 1).
- K_E is INDICATIVE (47 ≈ 100, referee C9: two omitted terms; brief range 60–190). Covered: K_E ∈ {60, 100, 190, 300}.
- Exterior (r > 100) sup-GP rows for |k| ≥ K_E (47 D1-e) do not involve the wall collar. **Not affected by this file.**
- **If GP-E is not adopted** (level-3 tail, 47 §6 i), the sup-GP time tail stays on D, the e-slot runs over all k, and the fallback (#4) applies.

## 2. Computation [INDICATIVE]
- Kernel: `scripts/collar_m1_kernel_filon.py` (41's exact heat representation and IBP tail; linear Filon in s, so cost is k-independent), tables on r ∈ [1e-5, 1.6] (`RMAX=1.6 TAG=_r2`), beyond r = 1.6 the closed-form S kernel × ρ (ρ = max O/S on [0.8, 1.6] ≤ 1.006 for k ≥ 200).
- Functional + path lemma: `scripts/collar_m1_largek.py` (41's Γ_∇ and envelopes; t-list down to 1e-7 because δ* ≈ 0.2–0.4 ℓ_k falls below 41's first node at large k); fine-t post of `collar_m1_post.EH`.
- Sure form: `collar_m1_largek.py TABLE 90 2` (|z| ≤ 2 part) + `collar_m1_aux.py TABLE` (C_cmp, T₂).
- Assembly: `scripts/eblock_vel_assemble52.py` (43's assembly with E_col from `scripts/collar_largek_values.json`, log-interpolated between direct values, k^{7/8} beyond the last one; now also prints the K_E variants).

### 2.1 Values (Ω = 0.42, half-plane, E_H in the 41 path-lemma form, no W-variation)

| k | table | β = 0 / 90 / 180 / 270° | δ* | δ*/ℓ_k | E_H/k^{7/8} | sure form |
|---|---|---|---|---|---|---|
| 26 | 41 | 1146 / 1205 / 1207 / — | 1 | — | — | 1626 |
| 100 | 54×37 F.02 | — / **1950** / — / — (41 full table: 1952) | 0.010 | 0.37 | 34.7 | 2159 (41) |
| 200 | 36×37 F.02 | **3402** / 3395 / 3393 / 3394 | 0.0063 | — | 33.2 | **3702** |
| 300 | 54×37 F.02 | **4781** / 4776 / 4777 / 4775 | 0.0040 | 0.26 | 32.5 | **5174** |
| 1000 | 54×37 F.02 | **13334** / 13323 / 13319 / 13322 | 0.0030 | 0.35 | 31.6 | (14614, json) |
| 3000 | 54×37 F.02 | 34441 / 34438 / 34441 | 0.0011 | 0.21 | 31.2 | (37572) |
| 1e4 | 54×37 F.02 | 97775 / 97762 / 97755 | 7.4e-4 | 0.27 | 30.9 | (106523) |
| 3e4 | 54×37 F.02 | 255648 (β = 0, 90) | 3.1e-4 | 0.20 | 30.9 | (278398) |

- β-spread < 0.3% for k ≥ 200 (the drift direction stops mattering: O/S → 1).
- Runs k ≥ 1000 and k = 100/300 (54×37 tables) are from an earlier pass of this session (scratchpad logs E_a–E_d, K_a–K_b); the k = 100 row reproduces 41's full-table value (1950 vs 1952), which validates the r ≤ 1.6 + ρ·S far-field shortcut. k = 200 and all convergence rows below are new.
- Sure/half-plane ratio: 1.11 (100), 1.09 (200), 1.08 (300).

### 2.2 Convergence

| check | change | effect |
|---|---|---|
| s-quadrature (Filon) | c = 0.02 → 0.01 (Ns 4207 → 8394), k = 300, 20×19 | E_H 4751.9 → 4751.7 (4e-5); ν_j pointwise at k = 3e4: ≤ 7e-4 / 1.3e-3 / 3.0e-3 (j = 0, 1, 2) |
| kernel table | 20×19 → 54×37, k = 300 | 4751.9 → 4775.6 (+0.5%) |
| functional grid | 700×720 → 1000×1080 polar nodes, k = 300 | 4775.6 → 4773.4 (−0.05%) |
| far field | r ≤ 1.6 table + ρ·S vs 41's r ≤ 60 table, k = 100 | 1950 vs 1952 |
| drift-free cross-check | S model (closed form) at k = 300 / 3000 | 4676 / 34250; O/S = 1.022 / 1.006 |
| t < 1e-4 extrapolated share | — | 1.7% (200), 3.4% (300); irrelevant in the relevant range |

Runtimes: kernel 90–263 s (load 16 on 2 cores), each functional β-pass 25–60 s. All < 10 min; no pod needed.

## 3. Growth rate [PROVED-with-sketch]
**Proposition 3.1.** For fixed Ω and ν, E_H^{𝓜¹}(k) = C∞ ν^{−(1+α)/2} Ω^{−(1−α)/2} |k|^{(1+α)/2}·(1 + o(1)) as |k| → ∞, with C∞ ∈ (0, ∞) the path-lemma value of the scale-free functional below. With α = ¾: **E_H ~ k^{7/8}.**

*Sketch.*
1. **Scaling (drift-free S).** Put ℓ = √(ν/|λ|), λ = ikΩ. Substituting ξ = ξ′/ℓ in the symbol ℙ̂/(λ + ν|ξ|²) gives 𝔾^S(z) = ν^{−1} g(z/ℓ), with g the Leray-projected resolvent of symbol ℙ̂/(i + |ξ′|²), independent of k. So ν_j = |k|ν^{−1}ℓ^{−j}|∇^j g|(z/ℓ).
2. **Functional.** In 31 §2.1, Γ(t) = ∫ min(ν₁(x−y) + ν₁(x−y*), 2t′μ₂) W_b·gain/min(1, t′) dy. For t ≪ 1 the factor 1/t′ removes one length and W_b → 1 on the scale ℓ ≪ 1. Changing variables y = ℓy′ gives Γ(t) = (|k|/ν)[γ∞(t/ℓ) + O(ℓ)], with γ∞ the k-independent half-plane functional of g. Its near branch ∫_{|z|>t} t·|∇²g| ~ t ln(1/t) gives γ∞(τ) ~ c ln(1/τ) as τ → 0 (integrable). The data confirm a log slope ∝ k: 132 per e-fold at k = 26, 507 at k = 100.
3. **Path lemma.** E_H = sup_δ δ^{−α}(2∫₀^δΓ̂ + δΓ̂(δ)). With δ = ℓτ this is (|k|/ν)ℓ^{1−α}·sup_τ τ^{−α}(2∫₀^τγ̂∞ + τγ̂∞(τ)) + lower order. The sup is finite and attained at τ* = O(1): as τ → 0 the log singularity is integrable against τ^{1−α}, and for τ → ∞ the integral grows at most logarithmically, so τ^{−α}·log → 0. Hence δ* ≍ ℓ_k (data: δ*/ℓ_k = 0.2–0.4 ✓), and |k|ℓ^{1−α}/ν = ν^{−(1+α)/2}Ω^{−(1−α)/2}|k|^{(1+α)/2}.
4. **Drift.** 𝓜¹ − S has symbol ℙ̂·iξ₁/(D_O D_S). In scaled variables the relative size is |ξ₁|/|λ| = |ξ′|/(ℓ|λ|) = O((ν|λ|)^{−1/2}) = O(k^{−1/2}), so O/S → 1 (data: 1.022, 1.006 at 300, 3000). The t ≳ 1 part (Γ̂(1)-type, gain region, W-variation) grows only like k^{0.3} (Γ(1) = 106 → 401 over k = 100 → 1e4) and is lower order. ∎
- **Lower bound, too.** The rate is sharp (Θ, not O): γ∞ > 0 and the leading term is attained. So **no bound k^{β} with β < 7/8 holds**. That is 43's proviso (β = 0.75) failing, not a numerical accident.
- **Consistency with 43 Prop 2.5.** The velocity route must diverge; the collar diverges like k^{7/8}, faster than the interior's k^{3/8} = k^{α/2}. The interior functional has no 1/t′ gain, which is why it loses one power of ℓ^{−1}·… relative to the collar.
- **Constant (INDICATIVE).** ν^{−7/8}Ω^{−1/8} = 23.4, so C∞ ≈ 30.7/23.4 ≈ 1.31. Working bound: **E_H^{hp}(k) ≤ 34.7·k^{7/8} for all k ≥ 100** (the ratio is decreasing on every computed k, and the S-model limit is 30.7). Sure form: × 1.11.
- **What PROVED lacks for full rigour.** The O(ℓ) remainder in step 2 must be quantified (W_b Lipschitz on scale ℓ; gain factor near t′ = 1), and γ∞'s finiteness must be shown for the direction-resolved envelope (it is for the radial S envelope). Both are routine; neither is written out.

## 4. Assembly (`eblock_vel_assemble52.py`; θ grid 0.02–0.20)

| X | collar | e-block (θ-opt) | θ | worst k | e-block at θ = 0.087 |
|---|---|---|---|---|---|
| A: all k (fallback) | half-plane / circle / sure (k^{7/8} beyond 3e4) | 1568 / 1570 / 1573 | 0.087 / 0.087 / 0.086 | 1396 / 1336 / 1279 | ≈ same |
| A | sure, k^{1.0} beyond 3e4 | 1573 | 0.086 | 1279 | — |
| E: K_E = 300 | hp / circle / sure | 335 / 339 / 349 | 0.055 / 0.054 / 0.052 | 289 / 289 / 26 | 496 / — / 542 |
| **E: K_E = 190** | hp / circle / sure | **290 / 293 / 300** | 0.064 / 0.063 / 0.061 | 186 / 186 / 26 | **368 / — / 394** |
| E: K_E = 100 | hp / circle / sure | 277 / 278 / 297 | 0.067 / 0.066 / 0.062 | 26 | 302 / — / 338 |
| E: K_E = 60 | same as 100 | 277 / 278 / 297 | — | 26 | 302 / — / 338 |

- Other slots: f→e = 171, m→e = 10.7(1 + 1.71θ). Interior E_int as in 43. The CZ entries are unchanged.
- **In the energy range the collar is the binding velocity region for K_E ≥ ~150, and every collar value it uses is direct** (26, 100, 200, 300; log-interpolated between them, and no extrapolation for K_E ≤ 300).
- The circle column uses hp × 1.0342 (the earlier-pass convention; the 41 ratio at k = 100 is 1.024). The sure column is the defensible one.
- **θ choice.** The θ-optimum (0.061–0.067) cuts e by ~1e2 but raises the b row to 100/θ ≈ 1.5e3–1.6e3 and every wall Hölder-datum entry by 0.087/θ ≈ 1.3–1.4 (43 #9). While the wall block (1.8e4–3.9e4) binds, that is a net loss. **Keep θ = 0.087: e-block = 3.94e2 (K_E ≤ 190, sure), 5.4e2 if K_E = 300.**

## 5. Self-referee

| # | attack | outcome |
|---|---|---|
| R1 | "Does the collar really leave for \|k\| ≥ K_E? The collar GP rows are listed in 47 §1 as sup slots." | 47 §1 keeps sup slots on "collar ⊕ time tail" **for the harmonics the time tail does not take**. GP-E replaces the whole D-component for \|k\| ≥ K_E (47 §6 ii: "coercive on all of D (no spatial core)", "sup-GP rows … leave D entirely"). The wall collar is in D. **Survives, conditional on GP-E** (itself INDICATIVE, C9). 47 flags the exterior sup-GP question (D1-e); the exterior is not the wall collar. |
| R2 | "K_E is not established; the brief's 60–190 may be low." | Covered through K_E = 300 (the sup K_GP): ≤ 5.4e2 at θ = 0.087. For K_E ≤ ~1e3 use k^{7/8} from 300: at 1e3 the collar V (≈ 83 + 0.087·1.46e4 ≈ 1.35e3) would still sit below CZ (1.58e3). **Survives.** |
| R3 | "r ≤ 1.6 tables with S far field." | ρ ≤ 1.006 for k ≥ 200. The shortcut reproduces 41's full k = 100 value to 0.1%. At k ≥ 200, δ* ≈ 0.005 and the far field enters only through Γ̂(t ≥ 1). **Survives (INDICATIVE).** |
| R4 | "β sampled at 4 values." | Spread < 0.3% at k ≥ 200. **Survives.** |
| R5 | "36×37 table at k = 200 is coarser than 54×37." | The 20×19 → 54×37 step moved k = 300 by +0.5%. Take +1% on 3402 → 3.44e3; e-block at θ = 0.087 moves by ≤ 0.087·35 ≈ 3. **Non-binding.** |
| R6 | "The earlier-pass numbers (k ≥ 1000, the json) were not produced by you." | Re-derived here from the saved Γ arrays through `collar_m1_post.EH` (identical E_H). The s-quadrature (k = 3e4) and table/functional-grid (k = 300) checks are new. The sure values at k ≥ 1000 in the json are the earlier pass's (ratio ≈ 1.06–1.09 × hp); **used only in fallback A, where the answer is CZ-dominated.** |
| R7 | "The proof of the k^{7/8} rate is a sketch." | Yes (§3, last bullet). It is used only to (i) kill 43's proviso and (ii) extrapolate beyond 3e4 in fallback A, where CZ < V_col already from k ≈ 1.3e3. So the rate's rigour does not enter the recommended number. |
| R8 | "Assembly interpolates the collar between 26, 100, 200, 300 log-linearly." | E_H is smooth and monotone in k with a slowly varying log slope (0.35 on [26, 100], 0.80 on [100, 200], 0.84 on [200, 300]). The interpolation error is ≲ 3% at k ∈ (100, 200). **INDICATIVE.** |
| R9 | "W-variation." | Not in E_H (per referee N4); V_col adds 0.121a. ✓ |
| R10 | "Ω = 0.52." | Ω = 0.42 is worst at k = 26 (41, 43). The leading constant scales as Ω^{−1/8}, so 0.42 stays worst at large k. ✓ |
| R11 | "The θ-optimum and θ = 0.087 both reported. Which is adopted?" | θ = 0.087 is recommended (§4 last bullet). If the wall block is later rebuilt below ~1.5e3, re-optimise θ jointly. |

## 6. Proposed ledger lines (for 02; not edited here)

| leaf | proposed status |
|---|---|
| 41 R10 / REFEREE (41, 43) corr. 5: collar E_H at large k | **DONE (INDICATIVE).** Direct 𝓜¹ collar: 1950 / 3402 / 4781 / 1.33e4 / 3.44e4 / 9.78e4 / 2.56e5 at k = 100 / 200 / 300 / 1e3 / 3e3 / 1e4 / 3e4 (sure form 3702 / 5174 at 200 / 300). Growth Θ(k^{7/8}) (PROVED-with-sketch); 43's k^{0.75} proviso is false. |
| 43 e-block, current X | 1.56e3 → **1.57e3** (proviso removed; now unconditional on the collar, given the CZ floor). |
| 43 e-block, D1 = E (GP-E) | **3.94e2 at θ = 0.087** (26 ≤ k < K_E ≤ 190; 5.4e2 if K_E = 300); conditional on GP-E (47 C9). Wall Hölder entries unchanged at θ = 0.087. |
| carry | GP-E K_E derivation (47 D1-e / C9); arb version of the collar (41 §5); the O(ℓ) remainder in 52 §3. |
