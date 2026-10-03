# 371 — B1: continuum bound on G via the L-free form (368 add.2) + Schur tests. Float-closed; rigour = cell evaluation of fixed sums.

Half-line (odd class), kernels exact: F = 1[σ>η], J = 1[σ<η], S = JF = min(η,σ). Spaces: X = L²_w (hybrid w), χ ∈ L²_v,
v = w on [0,2], v = w(2)·((1+4)/(1+η²))^{1.5} beyond (scan VE∈{1,1.5,2,2.5,3}, VP∈{1,1.5,2,3}: this is the optimum).
Bound chain (all sign-agnostic, s = ±1):
  ‖K𝓖_ε₀‖ ≤ ‖φ̂_D′‖_{v→w} · ‖B + sε₀SN‖_{w→v} / (1 − ε₀‖𝒢̃ + S∘φ̂_D′‖_{v→v})
  μ_R ≤ ‖N‖_w + ¼ + ‖K𝓖‖,   c_S ≤ ‖K‖_w/(1 − ε₀(1+‖K‖_w)),   G ≤ (1+ε₀c_S)(1−ε₀)^{-½} exp(2ε₀μ_R/(1−ε₀)).
Each operator norm bounded by a Schur test on |kernel| (the optimal Schur bound = norm of the |kernel| operator, attained with its
singular vectors as test functions p, q), min with Hilbert–Schmidt.
Numbers (n 1501/2001/3001, η ≤ 40; converged to 3 digits):  q = ε₀‖·‖_vv 0.570, ‖K𝓖‖ ≤ 3.59, μ_R ≤ 5.42, c_S ≤ 2.70,
  **G ≤ 14.0**  (allowance 38.2 from 366/368 ⇒ ×2.7 margin).  ⇒ τ_eff 2.63, **Z₁ ≤ 0.174 < 0.340**.
Crude Schur with generic test functions fails (G 56–7e3): the loss is test-function choice, not cancellation.
Rigour still owed (mechanical): (i) evaluate the Schur sums sup_η ∫|K̃(η,σ)| q(σ)dσ / p(η) with FIXED p, q (piecewise-linear interpolants
of the computed singular vectors) by interval cell bounds — a theorem for any positive p, q; (ii) tail η > 40 (polynomial-weight zone)
by explicit envelope; (iii) the composite kernel SN (a 1-D integral of exact pieces) in arb. No discretisation of the operator enters.
Script: schur371.py (env VE, VP, NN, PERRON=1).

## 371r — cell-sup Schur version (schur371r.py, ~1 min)
Nonnegative upper kernels on cells (h = 0.01, η ≤ 40); Schur test with piecewise-constant Perron vectors (a theorem for any positive p, q).
Cancellations used exactly: X = 𝒢̃ + S∘φ̂_D′ has kernel σG(σ)(2 − σ²/2) for σ < η and 2η φ̂_D′(σ) for σ > η (since −G″ + φ̂_D′ = 2φ̂_D′);
S∘N has kernel min(η,σ)G(σ) + ∫₀^σ min(η,ρ) ρG(ρ)(1 − ρ²/4) dρ (h = (ρφ̂_D)′), closed form via H1.
Result: ε₀‖X‖ = 0.702, ‖B ± ε₀SN‖ ≤ 2.174, ‖φ̂_D′‖_{v→w} 0.723, ‖K‖ 1.625 ⇒ ‖K𝓖‖ ≤ 5.27, μ_R ≤ 7.14, c_S ≤ 2.89,
**G ≤ 28.6 ⇒ Z₁ ≤ 0.274 < 0.340** (margin 0.066). (Float optimum 14.0; the cell version loses ×2 via ε₀‖X‖ 0.57 → 0.70.)
Rigour status: kernels exact; cell sups = sub-sample max + 2× finite-difference gradient pad (not interval arithmetic); H1 by fine
trapezoid (error ≪ 1e-10); tail η > 40 not yet bounded (Gaussian factors ⇒ negligible, polynomial-weight F-part needs a Hardy line).
To finish to full rigour: interval cell sups (mpmath.iv / arb on the same cells) + the η > 40 Hardy tail — mechanical.
