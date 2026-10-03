# 265 — Grönwall fold of M[f_r] into r8c's energy chain (263 §4 lever 1)

Parameters: ν = 2/65, R₀ = 200, e^{−τ₀/2} = R₀^{−½} = 0.07071, D ∈ [1.36, 1.47] (point ends; 253), core (λ₀, R) = (0.98, 7), g = 0.96642, C² cut (no χ enters).
Inputs: 263 (rows, Z1_Mr = e₀[(F₀ʳ+F₁ʳ)Γ + B₀ʳΓ_g + F₀ʳC_∂τ], loop tolerance), 264 §1 (level-1 absorbed rate, level-2 Δa), A_ROUND4 l.43–57 (level-2 Q-inequality), l.1143–1232 (r8c C3), agrp_r8c_Dint.py (config, gammas, b0A).
Script (scratchpad `a265/gfold.py`, float wrapper around arb r8c_Dint; ≈ 40 s per D):
`OMP_NUM_THREADS=1 PPL_NU=0.03076923076923077 PPL_D=<D> [ROWS="F0 F1 F0τ B0"] [CD=<c_d>] python3 gfold.py`; its `P2` line → `a253/arb206_loop_Dint.py` (R8_G, R8_A, R8_C).
Rows (IND, R = 100 stand-in): F₀ʳ 0.382, F₁ʳ 0.425, B₀ʳ 1.334 (263). F₀τʳ = 0.74 (234/264; 263 lists no F₀τ). c_d = 0.943 (264 §1.2, IND).

## 1. Structure of the three M-pieces under an energy estimate. Status: **PROVED (algebra)**, rows IND
M[f]k = e^{−τ/2}{−(f-terms)k + f∂_τk + b∂_ηk}, b = ∫₀^η ∂_τf. Each carries e^{−τ/2}, so ∫_{τ₀}^∞ c e^{−τ/2} = 2c e^{−τ₀/2}.

| piece | level 1 (E = ⟨κk,k⟩_w) | level 2 (Q = −⟨L_ck,k⟩, test fn −L_ck) |
|---|---|---|
| zero order | 2e^{−τ/2}(F₀+F₁)‖k‖²: Grönwall | ≤ e^{−τ/2}(F₀+F₁)/g · ‖L_ck‖²: relative, time-decaying |
| ∂_τ (f∂_τk) | **not skew**; moved into κ = 1+e^{−τ/2}f: IBP in τ, cost ½⟨κ_τk,k⟩ ≤ e^{−τ/2}(F₀/2 + F₀τ) (an F₀τ-row, as the brief expected). Norm equivalence (1±e₀F₀) → factor √((1+e₀F₀)/(1−e₀F₀)) = 1.027 | κ^{−1}: relative e^{−τ/2}F₀/(1−e₀F₀)‖L_ck‖ |
| drift (b∂_η) | **not energy-neutral in w**: 2⟨bk′,k⟩_w = −⟨(b′+2m′b)k,k⟩_w, b′ = ∂_τf, \|2m′\| ≤ R/2 = 3.5 (core; tail 2r(R) = 1.19). Cost e^{−τ/2}(F₀τ + 3.5B₀). **No Γ_g** | e^{−τ/2}B₀c_d‖L_ck‖, c_d = sup‖k′‖/‖L_ck‖ |

So the C_∂τ = m₂ term of 263 (and its window-L² vs sup norm clash, 263 §2.2) **does not arise**: the ∂_τ piece is absorbed into κ at level 1 and into κ^{−1} at level 2. The drift's Γ_g-multiplier (the dominant 263 term, 0.35–0.41) is replaced by a rate term.

## 2. Level 1: Γ, Γ_g with the fold. Status: **REDUCED** (formula = 264 §1.1 with 3→R/2; arb-in/float-out)
Rate ε(c₂ + c₁/A) − g(1−k)/(1+εF₀/A), c₁ = F₀+F₁ + ½(2F₀τ + (R/2)B₀ + F₀/2) = **3.977**. Exponent = r8c's positive-part integral (sharper than the naive factor exp(c₁e^{−τ₀/2}) = 1.325).

| D | Γ base → fold | Γ_g base → fold | Z1_Mr (263 Neumann) → fold |
|---|---|---|---|
| 1.36 | 1.699 → **1.770** (×1.04) | 3.750 → **4.782** (×1.28) | 0.754 → **0** |
| 1.47 | 1.778 → **1.898** (×1.07) | 4.075 → **5.210** (×1.28) [interval Γ_g 4.291 base, not rerun folded] | 0.896 → **0** |

## 3. Level 2: Grönwall in a(τ) instead of the frozen Neumann. Status: **derivation here; Γ₁ IND (float RK4); rigorous ODE comparison routine**
Level-2 inequality (A_ROUND4 l.43, r8c): dQ ≤ −2(1−a)X² + 2XS, X = ‖L_ck‖ ≥ √(gQ). r8c freezes a = a(τ₀) and takes the invariant region → Γ₁ = 1/((1−a)√g).
**New:** every piece of a is ∝ e^{−τ/2}: a_g(ε) with ε = ε₀e^{−(τ−τ₀)/2} (a_g(ε)/ε increasing, so exact profile used), Δa(τ) = e^{−τ/2}[F₀/(1−e^{−τ/2}F₀) + (F₀+F₁)/g + B₀c_d], d₂ kept constant (conservative). Young with θ = 1−a(τ):
  **Q′ ≤ −g(1−a(τ))Q + S²/(1−a(τ)), Q(τ₀) = 0 ⇒ Γ₁² = sup_τ Q.** (Frozen a reproduces r8c's Γ₁ exactly.)
Requires only a(τ₀) < 1 (coefficient of X² nonnegative) — the same pointwise threshold as Neumann.

| D | a(τ₀) = a_g + Δa + d₂ | Γ₁ frozen/Neumann (264-type) | **Γ₁ Grönwall** | control: no M, base a_g decaying | base r8c Γ₁ (no M) |
|---|---|---|---|---|---|
| 1.36 | 0.536 + 0.176 + 0.005 = **0.717** | 3.591 | **1.380** | 1.204 | 2.216 |
| 1.47 | 0.600 + 0.176 + 0.005 = **0.782** | 4.656 | **1.457** | 1.246 | 2.580 |

- **Most of the gain is not from M.** The control column shows the base chain's own a_g is time-integrable and r8c's frozen Neumann was lossy (2.58 → 1.25 at D 1.47). Folding M on top costs only ×1.17.
- a(τ₀) < 1 at both ends (margin 0.22 at D 1.47): **the core Neumann obstruction of 263 §3.3 ((J): 1.11 > 1) is gone.**

## 4. Loop at R₀ = 200. Status: **REDUCED (planning; arb loop on planning inputs)**
The loop needs (a, n₀, n₁, LkJ, m₂). r8c's Gw, n₀, n₁, LkJ, m₂ formulas are derived with frozen a; their time-dependent versions are **not derived here**. Planning inputs:
- P1: all via a_eff := 1 − 1/(Γ₁√g) (0.263 / 0.302) — loop script returns **nan** (not diagnosed; not used).
- **P2 (conservative):** Gw, n₀, n₁, LkJ via a_eff; m₂ with c_τ frozen at a(τ₀); loop's own a = a(τ₀).

| D | a (loop) | n₀ / n₁ / LkJ / m₂ | b0_A | **loop (arb206, recomputed ent)** | 263 base (M not in) | 263 tolerance |
|---|---|---|---|---|---|---|
| 1.36 | 0.7168 | 2.241 / 3.477 / 2.335 / 7.329 | 10.90 | **0.402** | 0.620 | — |
| 1.47 | 0.7815 | 2.415 / 3.800 / 2.497 / 8.264 | 12.06 | **0.566** | 0.938 | — |

Sensitivity (D 1.47 unless stated):
| variant | a(τ₀) | Γ₁ Grönwall | loop (P2) | verdict |
|---|---|---|---|---|
| c_d = 3.04 (crude rigorous w-bound, 264) | 0.979 | 2.215 | **2.875** | FAILS |
| c_d = 3.04, D 1.36 | 0.915 | 1.801 | 0.961 | margin 0.04 |
| RS rows (1.09/1.65/F₀τ 3.85/B₀ 7.9, 263 planning) | **1.35 / 1.42** (D 1.36/1.47) | — | — | FAILS (a > 1); level-1 Γ_g 17.9–20.3 |

## 5. Does the chain close at R₀ = 200?
Checks on E-rows, c_d 0.943, P2: Z1_Mr absorbed (≡ 0); a(τ₀) < 1 ✓ (0.72/0.78); loop < 1 ✓ (0.40/0.57); Γ, Γ_g up 4–7% / 28% (these feed Z1 elsewhere — **not re-assembled here**).
**Verdict: closes at the planning/IND level on E-rows; NOT CLOSED.** What remains:
1. **c_d rigorous in L²_w** (flux-free odd class): 0.943 is Hermite-ladder IND; the crude 3.04 fails at D 1.47. Need c_d ≲ 1.8 (a(τ₀) ≤ ~0.9) — POD-light: an arb Rayleigh bound with r8c's Weber-core basis. **OPEN, now binding.**
2. Time-dependent re-derivation of Gw, n₀, n₁, LkJ, m₂ (window constants) — same ODE argument, routine; P2 is the planning stand-in. **REDUCED.**
3. Rigorous Γ₁: arb ODE comparison of §3 (monotone, scalar). Routine. **REDUCED.**
4. Level-1 drift: sup|2m′b| is bounded by 3.5B₀ (crude; b decays in η) — a direct sup|ηb| row would lower c₁. Optional.
5. f_r rows at x ≥ 200: **POD** (263 §2.1 command). The RS (rigorous-structure) rows fail outright (a(τ₀) > 1); the fold needs rows at E-scale.
6. Γ/Γ_g increase (×1.07 / ×1.28) must be re-fed into Z1/Z2 assembly (not done). d₂'s τ-decay and δ_skew not exploited.
7. F₀τʳ = 0.74 taken from 234/264, not 263's row set.
8. Interval D (not point ends) for Γ_g folded: not rerun.

## Summary
| item | result | status |
|---|---|---|
| M-pieces | ∂_τ: into κ (IBP in τ, cost F₀/2+F₀τ); drift: not skew in w, costs F₀τ+3.5B₀ at level 1, B₀c_d at level 2; C_∂τ norm clash removed | **PROVED (algebra)** |
| level 1 | c₁ 3.977; Γ 1.770/1.898, Γ_g 4.78/5.21 (D 1.36/1.47); Z1_Mr → 0 | **REDUCED** (rows IND) |
| level 2 | Grönwall ODE in a(τ): Γ₁ 1.38/1.46 (frozen-Neumann 3.59/4.66; r8c base 2.22/2.58); a(τ₀) 0.72/0.78 < 1 | **IND** (rigorous ODE routine) |
| loop | P2: **0.402 / 0.566** (base 0.620 / 0.938) | **REDUCED (planning)**; fails with c_d 3.04 (2.88 at D 1.47) |
| closes at R₀ = 200? | yes on E-rows + c_d 0.943 (planning); no on RS rows or crude c_d | **NOT CLOSED**; binding: rigorous c_d, f_r rows (POD) |

02_LEAF_LEDGER.md and REFEREE_LOG.md not edited.

## Referee 265
**R1. ∂_τ into κ. ACCEPTED with conditions.** Not really an IBP in τ: d/dτ⟨κk,k⟩ = ⟨κ_τk,k⟩ + 2⟨κk_τ,k⟩, so no boundary terms at τ₀/∞ arise (k(τ₀)=0 anyway). Valid only because the equation is κ∂_τk = L_ck + … (the f∂_τk term sits on the LHS); then 2⟨κk_τ,k⟩ = 2⟨L_ck,k⟩ exactly, with no κ-commutator in the dissipation. κ_τ = e^{−τ/2}(∂_τf − f/2), so the cost is ⟨κ_τk,k⟩ ≤ e^{−τ/2}(F₀τ + F₀/2); the "½" written before it in §1 must be dropped or c₁'s bookkeeping re-checked (c₁ uses ½(2F₀τ+F₀/2+…) — consistent only if the factor is on the 2⟨·⟩ side; state it once). Needs κ > 0: 1−e₀F₀ = 0.973 ✓. Level 2: κ^{−1} multiplies the dissipation, −X²/(1+e^{−τ/2}F₀), so Δa's term F₀/(1−e^{−τ/2}F₀) is correct (slightly generous). Requires L_c to be w-self-adjoint so Q′ = 2⟨k_τ,−L_ck⟩: inherited from r8c, cite it.
**R2. Level-1 drift. ACCEPTED in the core, GAP in the tail.** 2⟨bk′,k⟩_w = −⟨(b′+b w′/w)k,k⟩_w, boundary term zero since b(0)=0. No Γ_g ✓. But w′/w is not bounded on the whole line for a Gaussian-type weight; the "tail 1.19" needs b to decay, i.e. a sup|ηb| (or sup|w′/w·b|) row. Item 4 is **required, not optional**.
**R3. Level-2 Grönwall. ACCEPTED.** Young with θ = 1−a(τ) gives the ODE as stated; the frozen case reproduces r8c. a(τ₀) < 1 suffices because every part of a is nonincreasing (a_g(ε) monotone, ε ↓, Δa ↓, d₂ constant). The control column (2.58 → 1.25 with no M) is plausible and is the real finding. But it also shows r8c's *window* constants (Gw, n₀, n₁, LkJ) are frozen-a objects.
**R4. Loop 0.402/0.566 is NOT conservative.** P2 feeds Gw/n₀/n₁/LkJ at a_eff (0.26/0.30) instead of a(τ₀) (0.72/0.78). Only m₂ and the loop's own a are frozen. Until item 2 is derived, the loop number is optimistic; P1 = nan is undiagnosed. Rerun with everything frozen at a(τ₀) to get an honest upper bracket.
**R5. c_d is binding. AGREED.** At c_d 3.04, a(τ₀) = 0.98 (D 1.47) makes Γ₁ ∝ 1/(1−a) blow up, so it fails, as the doc says. c_d ≲ 1.8 needs an arb Rayleigh bound in L²_w over the flux-free odd class. The RS rows give a > 1, so the fold needs E-scale f_r rows at x ≥ 200 (POD).
**Verdict.** The fold removes 264's fatal Neumann obstruction: a(τ₀) < 1 at R₀ = 200 without going to R₀≈400. R₀ = 200 is **viable, conditional on**: (i) rigorous c_d ≲ 1.8; (ii) E-scale f_r rows at R₀ = 200 (POD); (iii) a sup|ηb| tail row; (iv) time-dependent window constants, or a frozen-a loop that stays < 1; (v) re-assembling Z1/Z2 with Γ_g ×1.28. Status **REDUCED**. Keep R₀≈400 as the fallback if (i) or (ii) fails.
