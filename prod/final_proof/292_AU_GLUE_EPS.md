# 292 — a_U room at R₀ = 300, glue convention, ε_ell in signed D-units at R = 7

Scripts in `scripts/a292/`:
- `au292.py` → `au292.log`
- `au_need292.py` → `au_need292.log`
- `eps292.py` → `eps292.log`, run as `OMP_NUM_THREADS=1 PPL_NU=0.03076923076923077 PPL_D=1.47 R0V=300 QT=0 python3 eps292.py`, then again with PPL_D=1.3635.

All three are float assemblies on arb inputs, the same arithmetic class as 272 and 291. Parameters: ν = 2/65, Re = 65.

## 0. Verdict
| item | status |
|---|---|
| 1. The a_U condition behind 273/291's ln B margin | **REDUCED (sharpened). Not proved.** At R₀ = 300 the requirement is a_U + sup\|w_A\| ≤ **0.0633**, not 0.033. |
| 2. Glue convention (256 R4, 273 §3) | **DECIDED: CLOSED (bookkeeping).** 105's parametrix has no pressure glue. The Neumann branch is void. |
| 3. ε_ell / Neumann rows at R = 7, R₀ = 300 | **REDUCED**, restated in signed D-units with no ‖q‖_e. It passes with a wide margin on the pod and IND inputs. It is not CLOSED because the inputs listed in §4 are still needed. |

## 1. a_U
**Correction to 273 §1.3, 281 and 291.** The figure "0.033 = 0.2 − 0.167" is an R₀ = 200 number.
- The Oseenlet part of δ̄ is 1.608232·D/√(R₀ − 1) (215, arb).
- At D = 1.47 it is 0.1676 for R₀ = 200 and **0.1367 for R₀ = 300**.
- So 291's T = 313.92 and its margin ln B < 64.0754 (0.075 to the budget) hold under **a_U + sup|w_A| ≤ 0.0633** at R₀ = 300, D = 1.47.
- At D = 1.3635 the corresponding room is 0.073.

`au292.log` gives the slack at R₀ = 300, for the τ = 1 row with the 600×2400 T:
- C_g ≤ 10 (ln B < 64.0) still holds for a_U + sup|w_A| ≤ **0.0911**. At that value the ln B margin is 0.
- The absorption cap 1 − δ̄I₃ ≥ 0.1 allows up to 0.267.
- For the τ = 0 row the budget allows 0.150.

What is available for a_U (277, R₀ = 300, ρ = 1): sup_U|w_R| ≤ C_U·N0 with C_U = 0.0801, and N0 = c_N A₁². The table is from `au_need292.log`.

| c_N | w_R share at A₁ = 0.86 | w_R share at A₁ = 1.63 | largest A₁ that fits in 0.0633 |
|---|---|---|---|
| 0.023 (model) | 0.0014 | 0.0049 | 5.86 |
| 0.15 (model) | 0.0089 | 0.032 | 2.30 |
| 0.97 (modulus) | 0.058 | 0.206 | 0.90 |
| 7.47 (Thm-A chain) | 0.44 | 1.59 | 0.33 |

- **Honest status: not proved.**
  - Only model c_N passes.
  - Both rigorous-shaped c_N fail at A₁ = 1.63.
  - The w̃ share is unbounded under the new split (277 Referee R1). It includes the harmonic part driven by the w_A trace.
  - sup|w_A| has only the M″ drift budget of 0.011. That is a budget, not a bound.
- If we assume the 0.011 budget plus a model w_R share, the total is ≈ 0.02–0.04. That fits 0.0633 but not the old 0.033.

## 2. Glue convention: decision
- 105 (v51–v62) builds the exterior as a **whole-plane** inverse: X on |k| < K and X_A (the G3 inverse on ℝ²) on |k| ≥ K.
- These are cut by χ₂. F is the velocity-form residual modulo single-valued gradients (Thm 103-1, Lemma 105-P).
- No Dirichlet or Neumann pressure trace is imposed at R₀. 105 §6 deleted every interface row.
- The exterior pressure is the whole-plane pressure of X/X_A, with kernel ∇Φ (12 §6.2).
  - Its source is in divergence form: Δp = −∂ᵢ∂ⱼ(…) + ∂ᵢ(…).
  - So p = O(r⁻¹), and it has no log r term.
  - Hence c₀ ≡ 0 off-solution as well as on-solution. **No rank-one projection is needed.**
- **Convention adopted, for 256 R4 and the 273 §3 "pressure glue" bullet:** there is no pressure glue. The exterior pressure is X/X_A's own pressure. The Dirichlet/Neumann alternatives describe the superseded pre-105 interface architecture and are void.
- 273 R5's "Accept PROVED, given the glue convention" therefore becomes unconditional.
- Edits to apply (not made here): mark 256 R4 and the 273 §3 glue bullet CLOSED by 292 §2.

## 3. ε_ell in signed D-units, R = 7, R₀ = 300
- Restatement:
  - f₀ sups F_k ≤ A·g_k + R_k for k = 0..3, where A = D/√(4πν) and g_k is the arb f_D profile (234).
  - R_k := sup|∂ᵏ(f − f_D)| is the **signed remainder**. It is grid-converged on the pod, with columns 0.70–1.10.
- The quadratic row is q = s_R·(a₁u + a₂v + B₀√((v+λ)u + u²/2)). It is written in these F_k and the τ-tail sups. **‖q‖_e does not appear anywhere.**
- The chain constants are 272/291's unified chain (`chain272.py`, unchanged).

Results at D = 1.47 (s_R, Γ_win 2.2333, e₀ 0.1365):

| scenario | ε_ell/D at t = 1.4 | Neumann at t = 1.4 / 2.8 / 8.5 | threshold t* |
|---|---|---|---|
| f_D only | 0.0472 | 0.105 / 0.148 / 0.319 | 31.3 |
| **pod envelope, R_k = 1.10, τ IND** | **0.0585** | **0.131 / 0.183 / 0.395** | **24.8** |
| R_k ×1.5 | 0.0641 | 0.143 / 0.201 / 0.433 | 22.4 |
| R_k = 1.10, τ ×4 | 0.0763 | 0.170 / 0.230 / 0.468 | 21.3 |
| R_k ×2, τ ×2 | 0.0757 | 0.169 / 0.234 / 0.496 | 19.5 |

- At D = 1.3635 every row is better: pod envelope t* = 32.2, Neumann 0.098 at t = 1.4.
- Without the quadratic row, t* = 52.7 / 66.6.
- **The threshold is ≈ 25 against IND t = 1.4–2.8.** This is consistent with 272's 25.91, which used the planning quad row. The signed form now gives that number a meaning.

## 4. Pod inputs still required
1. **R_k, k = 0..3, at R = 7 and Re = 65:** rigorous sup|∂ᵏ(f − f_D)| on the window. This means an arb or interval enclosure of the converged columns plus a grid-tail bound. The pass criterion is R_k ≤ 2.2 (scenario S4).
2. **τ-tail sups F0t, F1t, F2t, B0, E1t, E1r at R = 7.** Current values are the R = 100 IND stand-ins (234), and E1t is untrusted. The pass criterion is up to 2× those values.
3. **t = D_τ/D at R = 7** (still IND, 1.4–2.8). The pass criterion is t ≤ 19.
4. For item 1:
   - the direct w_R enclosure, giving c_N and ρ;
   - A₁ at Re = 65;
   - a w̃ bound under the 277 split;
   - a sup|w_A| bound in place of the 0.011 budget.

   The target is a total of ≤ 0.0633, or ≤ 0.0911 if we accept a zero ln B margin.
5. Item 2 needs nothing.


## Referee (v63, 2026-10-01)
ACCEPTED_WITH_NOTES.
- **§2 glue decision: ACCEPTED (CLOSED).**
  - 105's whole-plane X/X_A carries its own pressure, with a divergence-form source, so p = O(1/r) and c₀ ≡ 0.
  - 256 R4 and the 273 §3 glue bullet are CLOSED.
- **§1 correction 0.033 → 0.0633 at R₀ = 300: ACCEPTED.**
  - It is the Oseenlet 1.608·D/√(R₀−1) (arb, 215).
  - a_U stays NOT PROVED: only model c_N fits, and sup|w_A| is a budget, not a bound.
- **§3 signed D-unit ε_ell: ACCEPTED as REDUCED.**
  - t* ≈ 25 against t = 1.4–2.8.
  - The pod R_k enclosure is still needed.
- 291 §1's conditioning line ("≤ 0.033") must be updated to 0.0633.
