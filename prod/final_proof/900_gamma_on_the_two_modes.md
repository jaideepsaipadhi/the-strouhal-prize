# 900 — Γ measured on the two dominant modes: feedback −0.50, so it damps; join closed to ≈ 4e-6; g5 orbit back at 16 harmonics

> **Correction (901).** The boundary data used here had a quadrature error worth 1.6e-3 in the orbit. "Y_join ≈ 4e-6" and "margin 2.8" are withdrawn.

Floating point. X-norm and ℓ¹ norm of 897.

## 1. Method
𝒜 (frozen closure) is dominated by the slow mode U (gain 5168) and a second mode V (gain 971), 897. So Γ = ∂g/∂(orbit) was measured on these two only, by finite differences: orbit + εU → exterior solver → g, against the unperturbed run (ε = 4e-7 for U, 2e-6 for V, in unit-forcing scale). Then y = 𝒜 E Γ(·) was solved on g5 with K = 10 (`gamsolve.py`).

## 2. Result
For unit X-norm input: |𝒜EΓU| = 0.514 and |𝒜EΓV| = 0.090. Projected on span{U, V}:

| | from U | from V |
|---|---|---|
| onto U | **−0.504** | −0.079 |
| onto V | 0.027 | 0.012 |

Parts outside the span: 0.097 (U), 0.040 (V). So (I − T)⁻¹ multiplies the slow mode by **0.66**: its gain drops from 5.2e3 to about **3.4e3**. This agrees with the −0.4 seen indirectly in 898.

## 3. Check: the predicted jump works
Rounds s1 and s2 on g5 stalled (mismatch g_A 1.20e-4 → 1.05e-4, gain units). Solving (I − 𝒜EΓ)y = 𝒜E·(mismatch) with the 2×2 model predicted a correction of 8.8e-5; the orbit moved 7.8e-5. One verification round:

| | g_A | g_B |
|---|---|---|
| before | 1.05e-4 | 2.7e-5 |
| after | **3.8e-6** | **3.3e-6** |

**Y_join ≈ 4e-6.** The step also included the update of the exterior solver's own lagged far-field data (`cplL`), worth 2.1e-5.

## 4. Orbit
Grid g5, K = 16, Ω = 0.383158668, ‖P F‖ = 2.7e-8. Residual on the finer space 8.7e-7 (8.0e-7 at round s1). Stored in data/session_894/orbit_g5_K16.npz.

## 5. Budget with Γ
| | largest admissible Y (ℓ¹) |
|---|---|
| without Γ (897) | 2.7e-4 / 4.0e-4 |
| with Γ, 10 % allowance for the leftover part | **2.9e-4 / 4.6e-4** |

(conservative / measured second mode)

Y ≈ Y_grid 1.0e-4 (estimated, 899) + Y_join 0.04e-4 ≈ **1.0e-4**. Margin about **2.8**, or 4.4 with the measured second mode.

## 6. Limits
- U and V were computed on g1 and interpolated to g5.
- Γ is known on two directions only. A proof needs a bound for 𝒜EΓ on the complement; the only evidence is the small leftovers above.
- The finite differences hold the exterior solver's lagged far-field data fixed. That lag changes g by about 20 % of a round's mismatch, so −0.50 may shift somewhat.
- Z₀ including Γ has not been measured.
- Y_grid on g5 is an estimate; W's discretisation error is still unmeasured.

## Next
1. W's discretisation error in this norm (refine W on the final orbit, compare g through the measured gains).
2. Z₀ and the two modes on g5, with the rank-2 Γ correction built into 𝒜; 𝒜EΓ on random directions.
3. Then the interval enclosures.
