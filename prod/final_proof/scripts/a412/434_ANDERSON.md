# 434 — Anderson-accelerated coupled loop (rounds 11–16)

Status 2026-11-19. RUN. Scripts anderson.py (mixing on the tapered g vector, m = 3, θ = 0.24) and aloop.sh. Same resolution as 433.

| round | \|f\| = ‖taper(g_ext − g_used)‖_∞ | Ω | St | C_D | gal its |
|---|---|---|---|---|---|
| 10 (plain, 433) | 5.1e-3 | 0.383087 | 0.12194 | 1.4135 | — |
| 11 | 3.3e-3 | 0.382883 | 0.121875 | 1.4121 | 5 |
| 12 | 2.3e-3 | 0.382849 | 0.121864 | 1.4124 | 5 |
| 13 | 1.4e-3 | 0.382885 | 0.121876 | 1.4121 | 5 |
| 14 | 1.6e-3 | 0.382807 | 0.121851 | 1.4112 | 5 |
| 15 | 6.1e-4 | 0.382714 | 0.121822 | 1.4111 | 5 |
| 16 | 5.2e-4 | 0.382691 | 0.121814 | 1.4111 | 4 |
- ‖f‖ falls ×0.7 per round on average (plain relaxation: ×0.85); Ω has settled to **0.38269 ± ~3e-5** (St 0.12181, C_D 1.4111) at this resolution.
  (433's Aitken estimate 0.38303 was 0.1 % high.)
- The residual ‖f‖ ~ 5e-4 is approaching what the current W/BS resolution can resolve (W at 1e-3–1e-5 accuracy, 417); further rounds at this resolution have
  diminishing value. Next: raise W (ND, NE, K_W) and gal resolution, then continue the loop from round 16 (warm start).
