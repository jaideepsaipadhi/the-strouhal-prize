# 816 — ρ(A·δ) ≈ 0.054: defect correction converges fast; the Kelvin accuracy wall is gone

Power iteration on A_Y·δ with δ = Ψ'_inline − Ψ'_lagged (Schur maps, records slaved; A_Y = [(I − M)⁻¹]_YY on the
exact spectral complement; psiap.py, ayap.py, rho.sh), seeded with v₁ (A's top input direction):
| iter | ‖A δ x‖/‖x‖ | Rayleigh xᵀAδx/xᵀx |
|---|---|---|
| 1 | 0.0233 | 0.0027 |
| 3 | 0.0580 | 0.0224 |
| 4 | 0.0536 | 0.0509 |
Ratio and Rayleigh quotient meet at ≈ 0.05: **ρ(Aδ) ≈ 0.054** (iteration 2 was a restart artefact and is ignored).

Consequences (815):
- With the k-step defect-corrected inverse 𝒜_k, Z₁ = ‖(Aδ)^k‖ ≲ C_tr·0.054^k, where C_tr is the transient
  (non-normal) constant of Aδ. Even with ‖Aδ‖ as large as 807's pessimistic ~5, k = 4 gives Z₁ ≲ 5·0.054³ ≈ 8e-4.
- δ here is the lagged–inline gap, i.e. *larger* than the lagged model's true defect if the lagged closure is the
  better one; the true ρ is ≲ this.
- So the 2 % Kelvin datum no longer has to reach 1e-3: it only degrades A, which 3–4 corrections repair, provided DF
  is *applied* accurately (space-time residual evaluation, truncation-class like Y₀).
- Y and Z₂ pick up the geometric factor Σ‖(Aδ)^j‖ ≈ 1/(1 − 0.054)·(transient) — order 1.06 asymptotically.

Remaining for the budget: (i) the space-time DF·h evaluator (resw-type, linearised) to make Z₁ rigorous;
(ii) certified α₂ (Hessian Lanczos) since Z₂ sits at the threshold (805); (iii) the transient constant of (Aδ)^j.
