# 172 — Π_S at |m| = 1, 2 under the edge split (item 9) and the Dirichlet-fallback κ₁ / ε₀ (item 18), v29

Scripts:
- scripts/cA_dir_full.py → cA_dir_full.log (mpmath, < 10 s)
- db_meanflow.py / db_near.py at (0.03, 192) and (0.015, 384) → db_near_R40_fine.log, db_near_R40_f2.log (< 1 min each)

## 1. Item 9: Π_S under the edge split
**Where Π_S lives.** Π_S enters only 119-U's high-k bound, for |k| ≥ k₀ = 120 (138 Part B table: k = 120 … 10⁴).
**Decision (refines 171).** Split the edge at k_D := min(K_E, k₀) ≤ 120. Every harmonic with |k| ≥ k_D gets Dirichlet at R₂ = 100; DtN is used only below k_D. This is allowed per harmonic (108 §2.2). Theorem 1 needs no DtN there. 108 §2.3's P4 stays OPEN; the split does not touch it.
Consequence: the whole Π_S range is Dirichlet-edged. c_A is then the Dirichlet D₂ constant, which is finite. The DtN-edge Π_S of 138, which used c_A = 5.26 on Ω_e where c_A = ∞ at |m| = 1, 2 (171), is withdrawn.

**Correction to 121's c_A [COMPUTED, mpmath].** 121/72 computed γ in the class ω(R) = 0. The full Dirichlet D(A) has ω(R) free, which makes γ² the top eigenvalue of a 2×2 pencil in (ω(1), ω(R)):

| m | 1 | 2 | 3 | 4 | 6 | 10 |
|---|---|---|---|---|---|---|
| c_A, full D(A) | **5.693** | 2.734 | 1.581 | 1.414 | 1.323 | 1.275 |
| c_A, class ω(R) = 0 (121) | 5.257 | 2.687 | 1.581 | 1.414 | 1.323 | 1.275 |

- The ω(R) = 0 column reproduces 121.
- For m ≥ 3 the values equal 171's exterior values exactly (3/5, 1/2, 3/7 …), since the growing harmonics are negligible.
- **Dirichlet c_A for the full D(A) = 5.69**, ×1.083 over 5.26.
- DIRECTIVE, not yet rerun: 108 (v) / 85 step 5, 127/138's Tr, and 72's Agmon step must use 5.69.

**Π_S, Dirichlet edge, R₂ = 100 (127 formulas as coded in s3r_press.py: Π_wall = ν·1.0001/ρ_c′·Tr, Π_edge = ν(ρ_c/R₂)/√(R₂−1)·Tr; Tr × √1.083, conservative because only the ρ₁c_A term scales; IND like 138):**

| k | 120 | 200 | 400 | 10³ | 10⁴ |
|---|---|---|---|---|---|
| Π_S = Π_wall + Π_edge | 0.217 | 0.095 | 0.060 | 0.041 | 0.021 |
| vs withdrawn DtN value | +0.168 | +0.074 | +0.047 | +0.032 | +0.016 |
| a_k increase, ×(1.5/ℓ)P_ℓ = 4.98 (ℓ = ln(50/37)) | +0.84 | +0.37 | +0.23 | +0.16 | +0.08 |

**Reading.**
- At this layout (ℓ = 0.301) the ψ floor alone is (1.5/ℓ)P_ℓ ≈ 4.98. Against that, the increase is ≤ 5 % for k ≥ 400 and ≈ 17 % at k = 120. (138's '0.9' floor was quoted at a different ℓ.)
- At k = 120 it adds up to 0.84 to a_k. The a_k bound is O(1) there anyway, and it is absorbed through 112's loop Π_c (119 §3), not by smallness.
- So the split costs a factor that must be carried into the 119-U/Π_c numbers at k ≈ 120–200. It is not a failure.
- Alternative (not taken): keep DtN for k ≥ 120 with a localized wall-trace bound. That route needs local H² near r = 1 only, and the m = 1, 2 escape lives at r ≫ R₂. OPEN, and not needed.

## 2. Item 18: the Dirichlet fallback
### κ₁ on fine grids [IND]
The model is the per-harmonic linearisation about the pol_k16 time-mean, with Dirichlet at R_D = 40 and Ω = 0.44144, not the v29 interval.

| grid (hx/Nθ) | raw κ₁ | **bordered κ₁** | κ₀ | nearest eig dist |
|---|---|---|---|---|
| 0.06/96 (135) | 14.2 | 2.59 | 1.07 | 0.0083 |
| 0.03/192 | 35.0 | **6.17** | — | 0.0070 |
| 0.015/384 | 28.2 | **6.84** | 1.06 | 0.0106 |

- **Bordered κ₁ ≥ 6.84, ≈ 7 (IND).** Increments 3.58 then 0.67; a three-point geometric limit with a moving eigenvalue is indicative only. 135's expectation that the border removes the grid sensitivity is FALSIFIED: the coarse value 2.6 was ×2.7 low.
- Raw κ₁ is non-monotone because the mean-flow eigenvalue moves with the grid (dist 0.0070 → 0.0106).
- κ₀ = 1.06 is converged.

**Budget consequences (126/135/154 I10 arithmetic, IND):**
- DtN-edge k = 1: Π₁ = 1.2·7.0·(7e-3 + 4e-4 + ε₁) ≤ 0.1 ⇒ **ε₁ ≤ 4.5e-3** at κ₁ = 7; ≤ 3e-3 at κ₁ = 8 (margin). The old requirement was 2.5e-2; it is now ×5.5 tighter, but k = 1 still closes at ε₁ = 0 (Π₁ = 0.062).
- Dirichlet fallback R_e(k=1) = 300 needed κ₁ ≤ 3.5, so it is **dead**. R_e = 1000 tolerates κ₁ ≤ 44 at ε₁ = 0, so it stands. With ρ_R = 6.0e-3/(1.2·2.59) = 1.9e-3, the requirement is ε₁ ≤ 0.1/(1.2·7.0) − 1.9e-3 = **1.0e-2**.
- Caveat carried from 135 SR1: this is per-harmonic about the mean. The harmonic-coupled bordered κ₁ (tr_common fast_block, k ∈ {0, 1, 2}) is the rigorous version, and belongs to item 20. The 75κ̂₂ amplitude-mode risk (154 I6) is untouched.

### ε₀ [REDUCED: certificate form fixed, blocked on the certified core inverse]
ε₀ := ‖(C − C^T)y‖_{S₁}/‖C^Ty‖_{S₁} at k = 0 (126). Let C^T be the two-sided inverse of L_T, and C the computed inverse with a certified residual δ := ‖I − L_T C‖, taken in the Y-norm compatible with ‖C^T‖_{Y→S₁}. Then C^T L_T = I (the left-inverse property is what is used) gives C − C^T = C^T(L_T C − I), so
  ‖(C − C^T)y‖_{S₁} ≤ ‖C^T‖_{→S₁}·δ·‖y‖.
The relative ε₀ is therefore not the right certificate: its denominator ‖C^Ty‖_{S₁} can be small. **Book the absolute form instead**, Π₀ ≤ G₀κ₀ρ_R + G₀‖C^T‖_{→S₁}δ·(‖y‖/‖C^T y‖_{S₁}) with y the actual reflected data, or equivalently require δ·‖C^T‖_{→S₁}·r_y ≤ 9.6e-3 with r_y from the reflection data.
Certifying δ needs the certinv'd k = 0 core block at R_e = 1000: item 20 (bordered core) / 36 (B8). Not doable now.
Relevance: the Dirichlet R_e = 1000 fallback at k = 0 is needed only if the DtN reflection bound (item 17) fails.

## Status
| item | status |
|---|---|
| 9: Π_S under the split (Dirichlet for \|k\| ≥ k_D ≤ 120) | **DECIDED (IND numbers)**; the 119-U/Π_c recheck at k = 120–200 with a_k +0.84 is OPEN |
| Dirichlet c_A over full D(A) | **COMPUTED**: 5.693 (was 5.257, class-restricted); the reruns downstream are OPEN |
| 18a: fine-grid κ₁ | **DONE (IND)**: bordered ≥ 6.84, ≈ 7; R_e(k=1) = 300 dead; DtN ε₁ ≤ 4.5e-3; R_e = 1000 ε₁ ≤ 1.0e-2 |
| 18b: ε₀ | **REDUCED**: absolute certificate form; blocked on the certified k = 0 core inverse (items 20/36) |

## Referee (2026-09-29)
(1) ACCEPT; (2) ACCEPT: c_A 5.693 reproduced, and the class, pencil and scaling are all correct; (3) ACCEPT after quoting the 1.0001.
(4)–(6) AMEND, all applied: κ₁ is IND; ε₁ = 1.0e-2 at R_e = 1000; the left-inverse wording is fixed; the status lines are downgraded; the floor comparison is restated at ℓ = 0.301; P4 stays open.
