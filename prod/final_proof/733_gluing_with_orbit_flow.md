# 733 — Gluing residual with the orbit's own velocity and the production term (719's open item 4): 2.58e-5, unchanged

717/718 bounded the gluing term with a uniform stream Ū = e_x on the annulus 44 ≤ r ≤ 48. That model omitted the wake-sector
commutator (Ū_true − e_x)·∇ and the production term u_c·∇Ω̄.
glue3.py replaces both: it uses the round-4 orbit (/tmp/R48M176d) velocity (u_r, u_θ) and vorticity Ω̄(r,θ,t), all harmonics, on the
quadrature radii in the annulus. The mismatch is g(W₄) − g₄ (cplW176d vs gAA4), d = 4, 32 times × 1024 angles. The production term is
bounded in V′ by its flux form ‖|u_c|·|Ω̄|‖.

| quantity | value |
|---|---|
| ‖(∂_t + e_x·∇)(χδψ)‖ (reproduces 718's 2.49e-5) | 2.48e-5 |
| ‖(∂_t + u_orbit·∇)(χδψ)‖ | **2.39e-5** |
| ‖(u_orbit − e_x)·∇(χδψ)‖ alone | 2.2e-6 |
| production ‖|u_c||Ω̄|‖ (max|Ω̄| on the annulus 0.149) | 1.2e-6 |
| ν‖ω_c‖ (718) | 6.7e-7 |
| **gluing total** | **2.58e-5** |

The orbit velocity slightly reduces the transport residual: its deficit partly aligns with the mismatch. The production term adds
5%. 718's 2.6e-5 stands.

Y at cut 150 (732) = 1.52e-5 + 2.58e-5 + 1.24e-5 + ≲0.5e-5 ≈ **5.8e-5 < 6.6e-5**.
Of 719's open Y items, only exact d_rr in fields_at and outward rounding remain, plus W's own residual, which is now measured (723/732).
