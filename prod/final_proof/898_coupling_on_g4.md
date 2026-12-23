# 898 — Inner/outer coupling on grid g4: five rounds, last step 1.35e-5; both matching conditions recorded separately

> **Correction (899):** the vorticity data used here had a wrong cutoff; the converged closure is off by an amount that moves the orbit by 8.4e-5.

Floating point. One round: orbit → exterior solver W (recipe of 842; `cplrun.sh`) → closure data g = (g_A, g_B) → Anderson mixing weighted by the gains of 895 (`mixg.py`) → Newton on the orbit. Driver `cplloop.sh`, about 45 minutes a round on 2 CPUs. g now extends to |m| = 240 (before: zero beyond 128).

## 1. Convergence
Residual = (output g) − (input g), weighted 10/|m| for g_A and 2600/|m| for g_B, so its units are roughly the resulting change of the flow.

| round | g_A part | g_B part | orbit step (ℓ¹ norm of 897) |
|---|---|---|---|
| 1 | 6.8e-4 | **1.1e-2** | 1.19e-3 |
| 2 | 3.4e-4 | 8.6e-5 | 7.9e-4 |
| 3 | 2.4e-4 | 8.2e-5 | 2.5e-4 |
| 4 | 7.3e-5 | 2.5e-5 | 7.9e-5 |
| 5 | 3.5e-5 | 3.2e-6 | **1.35e-5** |

- **g_B.** The concern of 895 is settled: the old g_B data were stale. Unweighted, the mismatch fell from 2.6e-4 to 9.7e-7 in one round.
- The mixing predicts a residual of 2.1e-5 at the final input. It has not been evaluated by a sixth W solve. I take **Y_join ≈ 2e-5**.
- Final Ω = 0.383158307 (coupled) against 0.383157789 (old closure). Total movement 8.2e-4 in ℓ¹.
- Convergence of the loop says nothing about W's own discretisation error, which is not re-measured here.

## 2. First information on Γ
Between consecutive rounds the coupling map G has |ΔG|/|ΔX| = 0.73 and 0.54, with Rayleigh quotients −0.43 and −0.36. In the directions visited it contracts and alternates, so (I − G′)⁻¹ damps rather than amplifies. Two directions are not a norm bound.

## 3. Grid residual on the coupled orbit
‖F‖_{L²} = **1.85e-6** (1.64e-6 before coupling). **896 guessed that the error in the last cell came from missing g data. That was wrong:** with g to |m| = 240 the last cell still carries about 1.7e-6 of the total, mostly k = 0–2 and spread over all m up to 240. Next largest: the wall cell, 5.8e-7. Refining r = 44–48 is the obvious next step.

## 4. Budget (two-mode argument of 897, ℓ¹ norm)
| | |
|---|---|
| Y_grid, scaled from g1 → g4 (1.80e-3 × 1.85/17.5) | 1.9e-4 |
| Y_join | 2e-5 |
| **total** | **≈ 2.1e-4** |
| allowed (conservative / measured second mode) | 2.7e-4 / 4.0e-4 |

Fits, with margin 1.3–1.9. Y_grid is scaled, not measured, and assumes the present error is amplified like the old one.

## Still open
1. Split the last cell(s), then re-measure Y_grid directly.
2. Γ in the linearisation: the two modes, Z₀ and ‖𝒜‖ on g4 with Γ.
3. W's discretisation error in the norm of 897.
4. Interval enclosures; the sup lemma on the full exterior domain; an independent referee for Lemma P (892) and the lemma of 897.
