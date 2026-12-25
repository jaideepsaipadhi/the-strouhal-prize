# 902 — Matching closed to 2.2e-5; outer grid error measured; budget redone in the new norm; gluing turned into one operator bound

> **Superseded (905).** The overlap condition of §4 is no longer needed: matching ψ, ψ_r, ω, ω_r on r = 48 glues the flows exactly.

> **Corrections (903).** (1) The feedback on U is −0.53, not −0.8 to −1.1; use the 0.73 line of the budget table, not 0.55. (2) The slow outer grid convergence came mainly from linear interpolation of the phase, not from the side-data kink.

All numbers are floating point. Norms are those of 897 and 901. Orbit: g5, K = 16, Ω = 0.383160311.

## 1. Matching (inner flow ↔ outer solver)
| round | g_A mismatch (weighted by 1/|m|) | orbit change (ℓ¹) |
|---|---|---|
| start of 901 | 9.7e-5 | 1.6e-3 |
| 1 | 3.1e-5 | 5.7e-4 |
| 2 | 1.9e-5 | 8.0e-5 |
| 3 (this doc) | 4.1e-6 | **2.2e-5** |

## 2. Outer solver's grid error
Refinement of W at fixed 3 harmonics, everything else equal (24/48 does not fit in memory):

| grids | orbit change (ℓ¹) |
|---|---|
| 16/32 → 20/40 | 1.07e-4 |
| 20/40 → 22/44 | **6.1e-5** |

This is too slow for a spectral method on a smooth problem. The k = 0 data do converge fast at low m (the |m| = 1 change falls from 1.6e-7 to 1e-9). The k = 1 data hardly do (2.1e-6 to 1.6e-6). The outer iterations were stopped at |dSrc| ≈ 3e-7 in all three runs, so incomplete iteration may contribute.

So the error of the production grid is **at least about 6e-5, and could be 1e-4**. *Suspected cause, not checked:* the lateral boundary data of W are switched abruptly from far-field values to inner-flow values at r = 48. The two differ by up to 6.5e-5, which puts a kink into the data. If so, a smooth switch is a cheap fix.

## 3. Budget in the new norm (`modes_new.py`, `budget_l1.py`)
For k = 0 use weights: ‖v‖_{X₀} = max(3‖v‖₆, 4‖v₂‖₃, ‖∇v‖₂, ‖∂₁v‖_{6/5}, ‖Δv‖₂), and forces ‖f₀‖ = max(‖f₀‖₂, 0.54‖f₀‖_{6/5}).
- **The constant 0.40 survives** for all products (float; Hölder, lemma S0 of 901, and the 897 lemma).
- **No gain gets worse on the input side**, because the new force norm is at least the L² norm.
- On the output side the mean part of U drops from 3139 to 1832, and that of V from 963 to 477.

Products are now counted in ℓ¹ over time harmonics, as the proof needs. 897 mixed ℓ² and ℓ¹. For the slow mode this raises ‖Q(U)‖ from 4.9e5 to 1.76e6 and sup|U| from 473 to 776. The effect on the budget is small, because Q(U) enters multiplied by a².

| slow-mode factor from Γ | largest allowed Y, second gain 745 | second gain 1380 |
|---|---|---|
| 1 (no Γ) | 2.2e-4 | 1.7e-4 |
| 0.73 (feedback −0.50 plus 10 %) | 2.7e-4 | 2.1e-4 |
| 0.55 (feedback −0.8, §4) | **3.2e-4** | **2.4e-4** |

745 is V's own ℓ¹ size; 1380 = 971 × 1.42 is the conservative allowance used in 897. The 4.6e-4 of 900 is withdrawn: it used ℓ² numbers in an ℓ¹ argument. Still open: a gain bound for all directions beyond U and V in these norms (a third singular value has not been computed), and δΩ·∂_t.

## 4. Gluing
Treat the problem as a pair: inner flow u on r < 48 with closure data g, and outer flow with g = G(u). With 𝒜 the inner approximate inverse, eliminating the outer flow gives the operator I − T, **T = 𝒜EΓ**, Γ = ∂G/∂u. No cut-off functions and no commutators appear. This matters: a cut-off commutator of size ~1/L against a gain of 5e3 could not be made small on any realistic L.

So gluing needs three things:
1. **A bound on T.** Invert its part on span{U, V} exactly and show the rest, T′, satisfies ‖(I − T_UV)⁻¹T′‖ < 1.
2. **The outer solve exists** for data near the computed one. This is where the strip and the tail of 901 enter.
3. **Agreement on the overlap** x > 36, r < 48: two solutions with the same data there must coincide. It is a uniqueness statement on a small region where the flow leaves quickly. **Not proved.**

T tested on directions chosen to be bad: responses to force blobs in the wake, two of them at x = 44, next to the join (`outdirs.py`). Inputs have norm 1.

| direction | gain of 𝒜 | its U-part | off-span part | ‖T·‖ | on U | off span{U,V} |
|---|---|---|---|---|---|---|
| k = 1, x = 44 | 13.8 | 0.96 | 0.27 | 0.77 | −0.76 | 0.12 |
| k = 1, x = 20 | 18.1 | 0.88 | 0.48 | 1.02 | −1.01 | 0.15 |
| **k = 0, x = 44** | 4.6 | −0.14 | **0.99** | **0.23** | 0.22 | 0.09 |

- **The part returned outside span{U, V} is at most 0.15** in all three.
- The one direction that is almost purely off-span returns 0.23, part of it through its own small U-component.
- The two others are mostly U. They put the feedback on U at about **−0.8 to −1.1**, not −0.50. The value in 900 used the old quadrature. The 37 % overshoot in 901 points the same way. A stronger negative feedback damps the slow mode more, which helps.

Three directions are evidence, not a bound. The needed number is ‖T′‖ over all directions, which requires the adjoint of Γ.

## 5. Where the budget stands
Y = grid of the inner solution 1.0e-4 (estimate, 899) + matching 0.22e-4 + outer grid (§2).
With 0.6 to 1.0e-4 for the outer grid, **Y ≈ 1.8 to 2.2e-4**. Allowed: 3.2e-4 with V's own size as the second gain, 2.4e-4 with the conservative one. **Margin between 1.1 and 1.8.** Matching is no longer the limiting term; the two grid errors are.

## 6. Next
0. Smooth the lateral switch in W and repeat the grid test of §2.
1. Γ re-measured on U and V with the fixed quadrature.
2. A finer inner grid or one more correction step: Y_grid is now the largest term and is only an estimate.
3. The third singular value in the new norm.
4. The overlap lemma (§4, item 3).
