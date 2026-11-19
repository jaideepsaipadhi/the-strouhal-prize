# 415 — 412 S1 closed: the k = 0 W solver on [x₀, ∞) converges spectrally and lands on the group-A/Oseen asymptote

Status 2026-11-18. RUN. Script `a412/w_s1c.py` (w_s1b.py = failed intermediate, kept for the record).

## Formulation (what fixed 414's outflow failure)
- Unknowns φ = ψ − y (bounded) and W = xω (similarity-scaled; O(1) at x = ∞). x ∈ [x₀, ∞) via s = ln(x/x₀) = L(1+t)/(1−t), t Chebyshev (L = 2); η Chebyshev on [−EM, EM].
- Equations multiplied out analytically (A := x∂_x = ∂_s − (η/2)∂_η, B := √(νx)∂_y = ∂_η, ε = (νx)^{−½}):
  B²φ + (ν/x)(A−1)Aφ + νW = 0,
  (1 + εBφ)(A−1)W − ε(Aφ)(BW) − B²W − (ν/x)(A−2)(A−1)W = x²·S_Rey.
  Every coefficient is finite at x = ∞; there the operator is exactly the group-A OU operator −(B² + (η/2)B + 1).
- Rows: inflow (x₀ = 100) Dirichlet from the orbit; η = +EM: Bφ = 0, W = 0; η = −EM: φ(−EM) + φ(+EM) = 0 (Fix(S) oddness; without it φ has a per-s constant null mode, cond 1e16), W = 0;
  x = ∞: ∂_t φ = ∂_t W = 0 (the bare OU row at ∞ has the G′ kernel → singular).
- Newton, row-equilibrated: quadratic, 3–4 steps, cond ≈ 1e6.

## Results
- **Self-convergence (no Reynolds forcing):** probes agree to ~1e-6 at (N_s, N_η) = (32, 64) vs (40, 80); 24/48 already at 1e-5.
- **Asymptote:** at x = 1e30, W(η = 0.5, 2.5) = −2.534012, −2.827072 vs the Oseen/group-A profile W = Δ/(2√π ν)·G′(η) with the solver's own momentum deficit Δ = 1.529946:
  −2.534007, −2.827067. **Agreement 2e-6** — the W exterior hands over to the proof's group-A asymptotics exactly as 412 §3 requires.
- **With the orbit's Reynolds forcing:** probes wobble ~2 % with resolution. Cause: the forcing itself (orbit k ≠ 0 field, 414 §2: 5–15 % wrong downstream, plus the taper).
  This is not a W defect; S2 replaces it by W's own k ≠ 0 solve.
- Inflow momentum deficit 1.504 → 1.530 at ∞ (no forcing). EM matters for the inflow number (1.42 at EM 13) because the orbit's inflow includes potential displacement — to be handled by the harmonic (O) part in S3.

## Next: S2 (k ≠ 0 in W, phase-factored), with the Reynolds stress computed inside W.
