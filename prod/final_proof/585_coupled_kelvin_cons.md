# 585 — Coupled run with conservative-strip Kelvin feeding ψ₀(R) through the full-radius identity: still wrong, with ψ₀(R) off from the first step

Setup: couple_abc with GKCONS (Γ(R) = Γ_tot − Γ_owned − lost + Γ_annulus from the flux-form strip, 584), DECOMP (no double count, 583), DOV=2, p=10 basis, x1=400, ψ₀(R) via the identity of 581 with r_in ≈ 1 (PDEL=46.9), relaxation 0.5.

Bug fixed along the way: with DECOMP the coupled loop still used the old ext_vel, so the annulus got no disc velocity. It now uses ext_vel_dec at r > R_c.

| variant | defect r<10 / 20 / 48 | μ | ψ₀(R) at t = 0.1 / 1 / 8.2 (exact 0.0083 / 0.0098 / −0.0080) |
|---|---|---|---|
| identity with disc ω₀ everywhere | 0.163 / 0.086 / 0.054 | 0.995 | −0.0052 / −0.0111 / 0.0311 |
| identity with strip ω₀ on the annulus (SANN) | 0.125 / 0.068 / 0.046 | 0.998 | 0.0041 / 0.0070 / 0.0238 |

Both converge (|dA0| → 1e-3), and both land on a wrong fixed point. The error is present **at the first step**. Offline, on exact states, the same Kelvin Γ(R) is good to 1e-4 at early times (584). So in the coupled loop either the strip near R sees the wrong disc input (the disc states are themselves wrong through ψ₀), or the identity's sensitivity (∂ψ₀/∂Γ ≈ −0.62, plus the ω₀ integrals near R) amplifies small annulus mismatches.

## Status of the period-map exterior
- m≥1: solved, with the row-A Robin data from the strip, the overlap, and the p=10 basis. With exact m=0 data the half-period phase-mode defect is 0.57%.
- m=0: unsolved. Prescribing ψ₀(R) is accurate when the data is exact, but every closure route found so far either diverges or settles on a wrong self-consistent state: the secant update, the inner identities, and Kelvin through the identity. Prescribing u_θ(R) is the physically natural closure, but its weak form is broken (2.5% even with exact data). Kelvin is now good to 1e-3 early and ~1% late.

The most promising untried fix is to repair the slope-pivot (u_θ(R)) weak form, so that the conservative Kelvin Γ(R) can be imposed directly with no identity and no ψ₀ sensitivity. The 580/581 evidence says its vertex row is near-singular; the m=0 problem should be reformulated in u_θ variables (a 1D second-order problem) rather than as a 4th-order ψ problem.
