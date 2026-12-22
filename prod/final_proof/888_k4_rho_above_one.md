# 888 — k ≤ 4: deflated-GS PC loses contraction (ρ(E) ≈ 1.02)

> **CORRECTION (891):** every operator number below was measured at Re = 65 (ν = 2/65) on the Re = 50 orbit, because GAL_RE was unset. Treat the values as invalid for Re 50; the method stands.

Same construction as 886/887 with KS = (0,1,2,3,4), exact blocks for every k (A11_04, prowsk_4).
PC dumped to disk (4.5 GB pickle; reload in minutes, survives box restarts).

- Ritz of M = A₁⁻¹C₁A₀₂⁻¹C₂ (40 steps): 1.666², 1.615, 1.411, 1.217², 1.167², 0.871² — identical to k ≤ 3.
  The k = 1 ↔ rest coupling is unchanged by k = 4.
- Ritz of E (30-step H¹ Arnoldi): 1.019², 0.946², 0.909², 0.904². So ρ(E) ≈ 1.02 (k ≤ 3: 0.84).

Diagnosis: the "rest" block k ∈ {0,2,3,4} is preconditioned block-Jacobi (each k by its exact block,
couplings k↔k′ for k,k′ ≠ 1 dropped). Deflation only repairs the k = 1 ↔ rest loop. The dropped
rest↔rest couplings grow with the harmonic chain and push ρ past 1. Adding harmonics with this PC will
not converge to a contraction.

Next: two-level coarse correction on E. Z is a 30-dim Arnoldi basis of E, and
E′ = (I − Z(I−H)⁻¹ZᵀG(I−E))E, which is exact on span Z. Then measure ρ(E′). Longer-term fix: Gauss–Seidel sweep
inside the rest block (k = 0→2→3→4) instead of Jacobi.
