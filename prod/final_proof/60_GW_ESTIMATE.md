# 60 — Pre-orbit estimate of G_W, C_W, ‖τ‖_A and 40's true G_A

2026-09-28. Re = 65 (ν = 2/65, unit radius, U∞ = 1, so vorticity is in U/a units). Inputs: 45 §2 and REFEREE_LOG "referee of 45–46" (N2: threshold ≈ 3.8, C_W ≥ √2), scripts/gw_cw.py, 02 v10–v15 (read only; **02 NOT edited**), 05 §ff2seed, 30 §5.3.
Everything here is INDICATIVE. No quantity in this file is certified.

## 0. Status

| # | quantity | estimate | basis | label |
|---|---|---|---|---|
| 1 | FreeFEM run D raw data in sandbox | **absent.** Only /tmp/ffx/fake/nodal_D_*.txt (synthetic test data) and orbit65v5_ffseed_D_N24_K3.npy (a seed with ω ≡ 0 at the wall, 30 §5.3). No ff_wall_harm output beyond the 02 v11 table | search of /root/cyl, /tmp, tool logs | — |
| 2 | gw_cw.py on the ffseed file | G_W = 4.48, C_W = 2.03, ‖τ‖_A = 3.56, St = 0.0705: **unusable** (the harmonics are those of a near-potential seed, St is wrong by ×2, layout is pre-rdeal). Recorded only as a smoke test showing that the script runs | run in /tmp/rd | discard |
| 3 | sup_θ\|τ₀\| (mean wall shear) | **≈ 6–7** (≈ 6.6 at Cd_f ≈ 0.48; lower if Cd_f ≈ 0.42) | §2 physical model | INDICATIVE |
| 4 | ‖τ₀‖_A (θ-Wiener, k = 0) | **≈ 8–9** (Wiener/sup ≈ 1.32 for the model profile) | §2 | INDICATIVE |
| 5 | ‖τ‖_A (all harmonics, trusted data) | **≈ 9.5–11** | §3, two routes agree | INDICATIVE |
| 6 | G_W | **≳ 10** (G_W ≥ ‖τ‖_A, plus off-wall and (1+√(\|j\|/K)) weights) | §4 | INDICATIVE lower estimate |
| 7 | C_W | **≈ 2–3** (≥ √2 from the free stream alone; the mean-flow slip and the m ≠ ±1 modes add) | §4 | INDICATIVE |
| 8 | 40's true G_A = Σ_j sup_x\|∇U_j\|_F | **≈ 7–8** | §4 | INDICATIVE |
| 9 | **Is G_W ≲ 3.8?** | **No, very unlikely.** Even the mean wall shear alone (row 3, a sup, not a Wiener sum) is ≈ 1.6–1.8 × 3.8 | §5 | INDICATIVE, robust in direction |

## 1. What data exists
- The 02 v11 FreeFEM table gives the one-sided wall amplitudes max_θ|ω̂_k| = 0.330, 1.2e-2, 5.9e-4, 2e-5 (k = 1..4). **It has no k = 0 row**, and the k = 0 wall shear dominates every quantity here.
- The N96 per-harmonic breakdown of ‖τ‖_A = 11.22 is not saved in the sandbox. Only the total exists.
- At a no-slip wall, u = 0 gives ω = ∂_r u_θ = τ, and ∇U has only the ∂_r u_θ entry (∂_r u_r = 0 by continuity). So wall sup|∇U_j|_F = sup|τ_j|.

## 2. Physical estimate of the mean wall shear [INDICATIVE]
Script: scratchpad thw.py. It uses Thwaites on U_e = A sin θ with Re_a = Ua/ν = 32.5 and ζ = τ/(μU/a).

| A (edge speed) | sup ζ | at θ | Wiener/sup | Cd_f implied |
|---|---|---|---|---|
| 2.0 (potential) | 9.28 | 63° | 1.32 | 0.67 |
| 1.8 | 7.92 | 63° | 1.32 | 0.57 |
| 1.6 | 6.64 | 63° | 1.32 | 0.48 |

- **Calibration.** Cd_f = (4/Re_D)∫₀^π ζ sin θ dθ. At Re_D ≈ 60–65, the literature (Henderson; Dennis–Chang trend from Re 40) gives a friction drag of about 30% of Cd ≈ 1.39, so **Cd_f ≈ 0.40–0.45** (INDICATIVE, from memory, not re-sourced).
- The A = 1.6 row matches this calibration. It gives sup ζ ≈ 6–6.6 and ‖τ₀‖_A ≈ 8–8.8.
- Model caveats:
  - Thwaites gives separation at 136°, too late (the true angle is about 115–120° from the front).
  - The recirculation's negative vorticity is omitted. This raises the Wiener sum slightly.
  - Both caveats push ‖τ₀‖_A **up**, not down.
- Cross-check: the 40 R1 remark "plausibly 5–11" is consistent.

## 3. ‖τ‖_A from trusted components [INDICATIVE]
Weights ρ = 1. Harmonic ±k counts twice, as 2·W_k·max|ω̂_k|, where W_k ∈ [1, 3] is the θ-Wiener/sup ratio.

**Route (1): FreeFEM k ≥ 1 plus the physical k = 0.**
- k = 0: 8–9.
- k = ±1: 2·0.330·W₁ = 0.66–2.0.
- k = ±2: 0.024–0.072.
- k = ±3, ±4: < 4e-3.
- Tail k ≥ 5: the observed decay ratio is ≤ 0.05 per harmonic, so the tail is ≤ 2e-4.
- **Total ≈ 8.7–11.1.**

**Route (2): old N96 total, with the contaminated k ≥ 2 part swapped for FreeFEM.**
- N96 k = 0 and 1 matched FreeFEM (02 v10/v11).
- The contaminated N96 k ≥ 2 contribution is 2·(0.027 + 0.117 + 0.073)·W = 0.43·W ∈ [0.43, 1.3].
- Swapping it for the FreeFEM value (≤ 0.08) gives ‖τ‖_A ≈ 11.22 − (0.4…1.3) + 0.05 ≈ **9.9–10.9**.

The two routes agree at **‖τ‖_A ≈ 10 ± 1**. The 11.22 figure was inflated by only about 5–10%. The contamination was **not** the reason it was large: the mean wall shear is.

## 4. G_W, C_W and G_A [INDICATIVE]
- **G_W.** G_W ≥ ‖τ‖_A ≈ 10 (referee N2). Off-wall radii and the weight (1 + √(|j|/287)) ≤ 1.06 at |j| ≤ 1 only add. So G_W ≈ 10–12.
- **C_W.** The free stream gives √2 (m = ±1). The mean-flow near-wall and outer modes add a comparable amount; the potential-like ffseed field gives 2.03. So C_W ≈ 2–3. With C_W ≈ 2, the threshold is ≈ 3.8 (referee N2).
- **G_A (40's datum).**
  - Wall value: sup|τ₀| + 2Σ_k sup|τ_k| ≈ 6.3 + 0.69 ≈ **7**.
  - The interior sup of |∇U_j|_F is expected at or near the wall (the boundary layer). The rear stagnation and shear-layer gradients at Re 65 are O(1–2).
  - So G_A ≈ 7–8. Being a sup and not a Wiener sum, G_A < G_W.
  - This also means 19's assumed G₀ = 2.5 is low by ×2.5 (G₀ ≥ sup|τ₀| ≈ 6).

## 5. Verdict
- **G_W ≲ 3.8 is very unlikely.** The robust part of the argument is short: G_W ≥ ‖τ₀‖_A ≥ sup|τ₀|, and sup|τ₀| ≈ 6 on any calibration consistent with Cd_f ≈ 0.4. For G_W < 3.8 you would need Cd_f < 0.27, i.e. about 20% of total drag. That is implausible at Re 65.
- **Consequences** (45 corrected tables, INDICATIVE):
  - At G_W ≈ 10–12, K₃(½) ≈ 700–800 (≈ 760 at 11.22, uncapped Lemma E).
  - With G₀ ≈ 6 in place of 2.5, K_GP(½) rises to ≈ 410 (46 row 1, interpolating 5 → 377 and 8 → 473).
  - So the sup-route drift term needs a tail start of about 750, not 287.
- **Recommendation.** Do not wait on the rdeal orbit for this decision. Its role is now to confirm the ≈ 10 figure, not to decide between closing and not closing. Plan on the 46/47 energy-tail architecture, where G_tot ≈ 7–8 gives K_E ≈ 110–125.

## 6. Self-referee
- R1: The key k = 0 number is a boundary-layer model calibrated on a literature Cd_f value that is recalled from memory, not re-sourced. **It is INDICATIVE.** The direction of the conclusion survives a ×1.5 error, because 6/1.5 = 4 is still above 3.8.
- R2: W_k ∈ [1, 3] is a guess. It only moves the k ≥ 1 terms, which are ≤ 2 in total.
- R3: Route (2) assumes the N96 k = 0 part is trusted. 02 v10 says k = 0 agreed with N72 to 0.3%, and v11 says the interior agreed with FreeFEM to 2%, but no k = 0 **wall** comparison was ever tabled. A spurious k = 0 wall mode is unlikely: the bug was a k ≥ 2 radial-aliasing product.
- R4: The FreeFEM amplitudes are max over θ of one-sided coefficients. I assumed the ±k doubling. If they were already two-sided, the k ≥ 1 terms halve, which is immaterial.
- R5: gw_cw.py could not be exercised on any genuine Re 65 orbit in the sandbox. The only candidate file is a seed. The measurement itself is still owed: `remeasure_pod.sh` on the rdeal orbit.
- R6: Nothing here is a bound. "G_W ≥ ‖τ‖_A" is a proved inequality, but its right-hand side is estimated.
