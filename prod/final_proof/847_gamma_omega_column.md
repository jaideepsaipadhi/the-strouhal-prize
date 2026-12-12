# 847 — The Ω column of Γ

Γ (doc 846) held the frequency Ω fixed. Ω is an unknown of the space-time problem, so DF_true needs ∂g/∂Ω as one more column.

## Where Ω enters the coupling (grids frozen)
1. W wake residual: the explicit `i k Ω a_k` term (wjax.build).
2. Street Biot–Savart sources: phase Ph(x) = ∫ −Ω/(1−U_C√(130/z)) dz, exactly linear in Ω (cpl_jax.street_src).
3. Closure rows: `cl.dense_blocks(k, Ω)` (cpl_jax.rows_lin).
4. Street fine-grid count NF depends on Ω through `int(...)`; it is piecewise constant and frozen (derivative 0 a.e.).

All of 1–3 are taken by central difference (h = 1e-4·Ω) of maps that are affine in the state, so the difference is exact up to O(h²) in the Ω-nonlinearity only.

## Chain
g_Ω = ∂_Ω post|explicit + post_y · dy,
dy = −A⁻¹(∂_Ω res + J_d ∂_Ω prep) followed by the same self-coupling Picard as doc 846.

## Result (production configuration)
| quantity | value |
|---|---|
| ‖∂_Ω prep‖ (wake data) | 44.7 |
| ‖∂_Ω post‖ explicit (closure rows) | 3.47 |
| self-coupling Picard | 1.9e-1, 9.1e-4, 1.8e-5 |
| ‖g_Ω‖ total | **7.47** |

Cost: about 20 min (one W solve with Ω forcing, three Picard solves).
Stored: scripts/a412/gOm_847.npy.

Not validated end-to-end against a full nonlinear re-coupling at Ω±h (that needs a production couple.py run at shifted Ω, hours). Each piece is a central difference of an exactly affine map, so the risk is a missed Ω path, not truncation. Paths searched: every `Om` occurrence in cpl_jax.py and wjax.py.

## Status
DF_true = J_gal − E_rows·[Γ | g_Ω] is now complete in all input directions, forward. The transpose of the Ω column is just a dot product with the stored vector.
Next: Z₁ = ‖I − 𝒜·DF_true‖.
