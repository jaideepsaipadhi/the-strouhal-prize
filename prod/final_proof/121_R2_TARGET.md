# 121 — One (R₁, R₂) for the parametrix, the core layout, c_A and ‖C‖ at R₂ (round v22)

Owner of: this file, `scripts/R2_choice.json`, `scripts/r2_cA.py` (+`.log`), `scripts/r2_Cnorm.py` (+`.log`). Inputs: 108 §2, 109 §2, 112 §5–6, 80 §3.4, 97 item 4, REFEREE_LOG "108–112" must-fix (4).

| script | log | content | run |
|---|---|---|---|
| `r2_cA.py` | `r2_cA.log` | γ₁², γ₂² and c_A = 1/√(1−γ₁²) on {1<r<R₂}; a7_pressure's 4×4 Lagrange system with R a parameter | <10 s |
| `r2_Cnorm.py` | `r2_Cnorm.log` | streamline proxy for the L² core inverse vs (R₂, k), calibrated to 109's 3000 at R₂ = 100; F* | <30 s (OMP_NUM_THREADS=1) |

## 0. Decision
**(R₁, R₂) = (20, 10⁴)**, ρ_c = R₂ − 50, D₂ = {1 < r < 10⁴}, with Dirichlet at R₂. This applies to all of 108, 109 and 112.
- **Why this pair.** 112 is the only hard constraint with a threshold: Π_c < 1 at k = 1, 2 needs R₂/R₁ ≳ 200 (671 → 0.15 at k = 1 between 10³ and 10⁴). R₁ = 20 is best in every column.
- **Anything smaller fails 112.** R₂ = 10³ fails k = 1 (671) and k = 2 (1.03).
- **The caveat.** 112's k = 1 number uses a Ū-free proxy C (referee), so the threshold itself is IND. The choice should be revisited only if the Ū-carrying rerun of Π_c moves it.

## 1. What R₂ = 10⁴ costs (layout)
- **Two-level core.**
  - The fine level is 97's L80f on 1 < r < 100, unchanged: 28 elements, Σp = 563, ring-variable M ≤ 603 with the drop fix, n = 3.64e5 per harmonic.
  - The coarse "Oseen ring" covers 100 < r < 10⁴ and resolves only what is physically present there.
- **Size of the coarse ring for |k| ≤ 2.**
  - What is present there: the wake, with width √(4νd) = 3.5 → 35 over d = 10² → 10⁴, i.e. angular width ≥ 3.5e-3 rad, so M_e ≈ 900 at the outer end. The k-phase is removed by the streamline conjugation in the Nyström proxy only; physically k = 1 carries a wavelength of 14.3 along the wake.
  - Radial discretisation: ≈ 12 geometric elements (b/a = 1.5), p ≈ 16–24. The wavelength 14.3 is resolved at p ≈ 3 per wavelength per unit b−a. **The outer elements need p ∝ (b−a)/14 ≈ 230 at [6.7e3, 1e4], so use equal-length elements of length ~60 with p = 16 on r > 10³ instead: ~150 elements, Σp ≈ 2.4e3.**
  - Corrected count: n ≈ Σp·(2M+1) restricted to the wake sector is ≈ 2.4e3 × 2·(0.2·900) ≈ 9e5. Global M would be 2.4e3 × 1801 ≈ 4.3e6. Ring-variable M is only admissible with the 97 drop rule, and M rises outward here, so there is no drop at M.
  - **So |k| ≤ 2 costs n ≈ 1–4e6 per harmonic (×3–12 on L80f), for 5 harmonics.** This is the dominant cost of the choice and it is IND.
- **|k| ≥ 3.** The harmonic content decays on 1/(νk²Ω²) ≤ 19. The coarse ring then carries only M ≈ 64 and p ≈ 8 on ~12 geometric elements, so n ≈ 1.6e4 (+4%). These harmonics can have D₂-Dirichlet much closer, per 108 §2.2's per-harmonic BC, **but the geometric D₂ is one domain**, because x̄ couples the harmonics.
- **Net effect.** Cost grows only in the 5 lowest harmonics. Against 80's r ≤ 100 core (1.82e6 global M, or 3.64e5 L80f), those 5 harmonics go up ×3–12 and the rest by ~+4%.

## 2. c_A at R₂ (`r2_cA.log`, mpmath, IND; R = 100 reproduces 72's 5.26)
| R₂ | 100 | 300 | 10³ | 3·10³ | **10⁴** |
|---|---|---|---|---|---|
| γ₁² | 0.96381 | 0.99290 | 0.99897 | 0.99984 | 0.999980 |
| c_A (m = 1) | 5.26 | 11.9 | 31.2 | 78.3 | **222** |
| c_A (m = 2) | 2.69 | 3.07 | 3.44 | 3.74 | 4.05 |
| Agmon factor √c_A | 2.29 | 3.45 | 5.58 | 8.85 | **14.9** |

- **The m = 1 pressure resonance grows ≈ R₂/ln R₂.** In Z₂'s Agmon step (72 §5 / 59 §4.4) the factor goes 2.29 → 14.9, i.e. ×6.5.
- **Mitigation (not done).** Split off m = 1 in the Agmon step, since m = 2 costs only 4.05, and bound the m = 1 part directly. m = 1 is a 1-D radial problem, and that is where the resonance lives.

## 3. ‖C‖ at R₂ (`r2_Cnorm.log`, IND)
**The proxy.**
- Along a streamline of length 2R₂ with inflow Dirichlet, the unitary phase conjugation turns ikΩ + ∂ₓ − ν∂ₓₓ into ∂ₓ + a_k, with a_k = νk²Ω² (Ω = 0.438, 1/(νΩ²) = 170).
- The L² inverse norm is g ≈ min(4R₂/π, 1/a_k).
- It is calibrated as ‖C‖ ≈ 3000·g(R₂)/g(100), which treats 109's placeholder as transit-dominated at k = 0.

| R₂ | 100 | 10³ | **10⁴** |
|---|---|---|---|
| g, k = 0 | 127 | 1273 | 1.27e4 |
| g, k = 1 / 2 | 84 / 37 | 165 / 42 | 170 / 45 |
| ‖C‖, all k in L² | 3e3 | 3e4 | **3e5** |
| ‖C‖, k ≥ 1 only | 2.0e3 | 3.9e3 | **4.0e3** |

**Target.** F* = (1−Z)²/(2L‖A‖²), with Z = 0.5 and L_c = 454, using 109 §2's quadratic sensitivity:
- **k = 0 in L²: F* ≈ 3e-15.** This FAILS at every R₂ ≳ 300. It is the same obstruction as 112 §6, now on the C side. **So k = 0 must be carried in the 12-type weighted norm (REQUIREMENT K0), whose Oseen inverse is R₂-independent (≈ 3.8e3, 12/83).**
- **With k = 0 in the weighted norm and ‖C‖ ≈ 4.0e3: F\* ≈ 1.7e-11.** If the ×6.5 Agmon factor of §2 enters L_c in full, this becomes **≈ 2.7e-12**. **Both clear 1e-12**, since 4.0e3 < 1.66e4. The margin is ×2.7 in the worst case.
- **Not booked here: the m-th order parametrix factor.** The referee put ‖A_m‖ at ×50–100 in Z₂ at k = 1. If it is needed, it alone costs ×50–100 in F* and **breaks 1e-12**. So the target requires 112's loop to close with the first-order parametrix, i.e. Π_c < 1 directly, which 112's table gives at (20, 10⁴) pending the Ū-carrying rerun.

## 4. Status table
| item | status | evidence |
|---|---|---|
| One (R₁, R₂) across 108/109/112 | **CLOSED (decision)**: (20, 10⁴) | §0, R2_choice.json |
| Core layout cost at R₂ = 10⁴ | REDUCED (IND): two-level; ×3–12 on the 5 lowest harmonics, +4% on the others | §1 |
| c_A on D₂ | **REDUCED (COMPUTED, mpmath float)**: 222 (m = 1), Agmon ×14.9; interval certificate OPEN (1-D, cheap) | §2, r2_cA.log |
| ‖C‖ on D₂ | REDUCED (IND proxy): 3e5 in L² at k = 0 (FAIL); 4.0e3 for k ≥ 1 | §3 |
| Target at R₂ | REDUCED (IND): 1.7e-11, or 2.7e-12 with the Agmon penalty. Conditional on K0 (weighted k = 0) and on no m-th order parametrix | §3 |
| Weighted k = 0 C certificate; certinv on D₂ | OPEN (production) | — |

## 5. Self-referee
- **R1 (calibration).** 3000 is a placeholder. Scaling it by the k = 0 transit ratio assumes the placeholder is transit-dominated at R = 100.
  - If it is wall-dominated instead, ‖C‖ at k ≥ 1 is ≈ max(3000, transit share), which is still ≲ 4e3.
  - Either way the conclusion (k ≥ 1 saturates at 1/(νΩ²) ≈ 170 streamline units, k = 0 grows ∝ R₂) is structural, not a calibration artefact.
- **R2 (proxy).**
  - The 1-D streamline model drops the pressure, the wall recirculation and the non-uniform Ū.
  - The pressure potential return path (111/112 referee) can add non-local coupling. The proxy can therefore underestimate ‖C‖ at k = 1.
  - Treat 4.0e3 as IND with unknown safety factor. The 1e-12 budget tolerates ×4 (or ×1.6 with the full Agmon penalty).
- **R3 (numerics).** In r2_Cnorm, the k = 4, 8 entries at R₂ ≥ 3e3 are Nyström under-resolved (flagged in the log). The exact limits 1/a are 10.6 and 2.65. They do not affect sup_k.
- **R4 (layout).** The coarse-ring count in §1 is an estimate. The wavelength-resolution correction (equal ~60-length elements beyond 10³) dominates it and is not run through 55/56's cost model. The γ_Σ / oblique-angle constants (80/97) have not been checked on coarse elements.
- **R5 (c_A).** c_A grows with R₂ because the m = 1 {r, r log r} pressure mode becomes nearly Δ-parallel. This is genuine and not a quadrature artefact: the breakpoints were extended to R₂, and R = 100 matches 72 to 4 digits.
