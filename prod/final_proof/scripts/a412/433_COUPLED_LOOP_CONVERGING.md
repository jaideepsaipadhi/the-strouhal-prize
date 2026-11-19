# 433 — Coupled orbit loop (gal R = 100 ⇄ W x ≥ 60 + Biot–Savart exterior) now runs stably and converges: Ω → 0.38303 (St 0.1219)

Status 2026-11-19. RUN. Fixes over 420 and the resulting rounds.

## Fixes
1. **Biot–Savart quadrature of the street (k ≥ 1) was under-resolved** — the root cause of 420's round-4 blow-up. W stores the smooth envelope a_k; the physical source is
   a_k e^{ikΦ(x)} with wavelength ≈ 15, but W's nodes (16 per domain, domains up to 1100 long) cannot integrate the phase. The resulting spurious net circulation fed a
   log-kernel ψ_k of 0.1–0.3 into the lateral data (true value ≲ 1e-3), which drove the street and then the mean to diverge. Now the envelope is resampled
   (barycentric, ≈ 12 points per wavelength, 1.5e5 sources) and the phase integrated exactly.
2. **k = 0 lateral condition = Neumann data from the exterior** (B φ = √(νx)(u_BS − 1) at η = +EM, odd pairing at −EM) instead of Dirichlet ψ values: insensitive to the
   gauge/far-tail constants of the BS sum.
3. **g relaxation 0.24 with a high-m taper** (|m| ≤ 32 full, 0 beyond 40) on the update: un-tapered updates carried high-m noise in g_B (k = 0, 1; |m| 41–48) that stalled
   gal's line search; the measured outer derivative in Ω is ≈ −3.2, so θ = 0.5 oscillated (|factor| ≈ 1.1) and θ ≈ 1/(1 + 3.2) is near-optimal.

## Rounds (R = 100, gal 12,10,48,10; W ND 16, NE 32, K_W 3; each gal solve converged to |R| ≈ 5e-11)
| round | θ | \|g_ext − g_prev\| | Ω | St | C_D |
|---|---|---|---|---|---|
| 2 | 1 (from g180 seed) | — | 0.383841 | 0.12218 | 1.4254 |
| 3 | 0.5 | — | 0.386592 | 0.12306 | 1.4194 |
| 4 | 0.5 | 4.0e-2 | 0.383408 | 0.12204 | 1.4185 |
| 5 | 0.5 | 2.2e-2 | 0.386901 | 0.12315 | 1.4178 |
| 6 | 0.15 (tapered) | 1.3e-2 | 0.384907 | 0.12252 | — |
| 7 | 0.24 | 8.6e-3 | 0.383627 | 0.12211 | 1.4139 |
| 8 | 0.24 | 7.3e-3 | 0.383282 | 0.12200 | 1.4138 |
| 9 | 0.24 | 6.3e-3 | 0.383151 | 0.12196 | 1.4137 |
| 10 | 0.24 | 5.1e-3 | 0.383087 | 0.12194 | 1.4135 |
- Ω increments −1.3e-3, −3.4e-4, −1.3e-4, −6.4e-5 (ratio ≈ 0.4–0.5) ⇒ **Aitken limit Ω ≈ 0.38303, St ≈ 0.1219, C_D ≈ 1.413** at this resolution.
  (Williamson's Re 50 fits give St ≈ 0.1225–0.1231 — within ≈ 0.5–1 %.)
- ‖Δg‖ contracts only ×0.85 per round (slow non-Ω modes of g) — plain relaxation needs ~60 rounds for 1e-6; **Anderson acceleration on g is the next step**.

## Next
1. Anderson(m = 3–5) on the g vector (per round: couple ≈ 4 min + gal ≈ 5 min).
2. Resolution: gal (E, M) and W (ND, NE, K_W ≥ 6), then the convergence table of Ω, C_D and g.
3. Residual estimator for the assembled x̄ (gal on r ≤ 100, W + BS beyond).
State: orbits /tmp/cpg{2..10}/orbit.npz, W solutions /tmp/cp{1..10}/w.npz (round 10 orbit copied to data/re50/).
