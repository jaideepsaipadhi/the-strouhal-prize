# 721 — W residual in physical-area L² per band: the kinematic error is an edge layer at η = ±8 plus a slow far-field drift; vorticity residual ≤ 4e-5

RESL2 option added to w_s3's RESID mode: √(Σ|res|² dA), dA = |∂x|·|∂y| from the node coordinates, per band; ps₁ split into the edge strip
|η| > 0.9·EM and the interior. Same dump/grid as 720.

| x band | R2/x² (mean vort.) | a₁ (k=1 vort.) | R1 (mean kin.) | ps₁ edge | ps₁ interior |
|---|---|---|---|---|---|
| 48–56 | 7e-8 | 9e-9 | 3e-8 | 2.1e-6 | 2e-8 |
| 64–83 | 1.1e-5 | 1.1e-6 | 1.4e-5 | 7e-9 | 4.8e-7 |
| 83–156 | ≤ 3.2e-5 | ≤ 3.9e-6 | ≤ 1.5e-4 | ≤ 6e-6 | ≤ 3.4e-6 |
| 156–295 | 3.5e-5 | 6.7e-6 | ≤ 5.7e-4 | 5e-4 → **1.4e-2** | 3e-5 → 1.2e-3 |
| 295–1057 | ≤ 3.7e-5 | ≤ 6e-6 | 2–3e-3 | **2.6e-2 → 0.27** | 1.4–3e-3 |
| 1057–2000 | 8.5e-6 | 3e-9 | **1.0e-2** | **0.27** | 7.7e-4 |

## Reading
- Vorticity transport is resolved everywhere: R2 ≤ 3.7e-5 and a₁ ≤ 6.7e-6 in area-L².
- The kinematic error has two parts.
  - The **edge layer** at η = ±8: the street ψ meets the Biot–Savart lateral data with a mismatch confined to the outermost Chebyshev rows.
    Its H⁻¹ size is roughly L² × layer width (0.1–0.2 at x ~ 10³), i.e. 0.03–0.05 for x ≳ 600.
  - A **slow interior drift** in R1 (mean φ) growing to 1e-2 at x ≳ 1000. The large area weights it heavily, even though the pointwise values are
    O(1e-4).
- The fix for the definition of x̄ (720) stands: take the velocity from W's vorticity by exact Biot–Savart. The genuine NS residual is then
  (vorticity residual) + (u_BS − u_W)·∇ω̄, with ‖u_BS − u_W‖ ≲ ‖ρ‖_{H⁻¹}, ρ the kinematic residual above. Downstream, ∇ω̄ is small
  (the spread wake), so the product is likely O(1e-6–1e-5) pointwise. It is not yet computed.

## The question that decides it: which norm, and which inverse, multiplies the far-field residual?
In the Y₀ ≤ bY route, b ≈ 9.4 is the **disc-only** bound with the exterior slaved (660–664). A residual living in the far field enters through
the slaved exterior's own resolvent, which is not the disc b. The certified far-field inverse is ‖𝓛₁⁻¹‖ ≈ 158–215 in its weighted norm (644–646).
With Y₀ ≲ 6e-4 overall (717), a far-field residual R_far gives ≈ 200·R_far, so **R_far ≲ 3e-6 in the far-field norm** would be needed.
The vorticity residuals above (≤ 4e-5 area-L², unweighted) are **not** obviously below that. The far-field norm's weights (decaying in x) may
rescue it; that has to be checked against 660–664's norm definition before any claim. **This is now the binding question for Y₀.**
Next: read off the far-field weighted norm from 660–664, re-evaluate R2 and a_k in it, and form the induced kinematic term.
