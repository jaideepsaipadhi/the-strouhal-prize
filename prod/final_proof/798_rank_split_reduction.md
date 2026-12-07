# 798 — Reducing the NK gap mathematically: b never needs to appear; only A·r and A·D²F do, and A is low-rank-dominated

## 1. The budget was over-factored
The Kantorovich inequality used so far is 2·Y₀·b·Z₂ < (1−Z₁)², with Y₀ = ‖r‖, Z₂ = ‖D²F‖ measured *without* A,
then multiplied by b = ‖A‖ twice over (once in Y, once in Z₂). The theorem itself only needs
  Y_A := ‖A F(x̄)‖,  Z₂_A := sup_{‖h‖,‖k‖≤1} ‖A D²F(·)[h,k]‖,  Z₁ := ‖I − A DF(x̄)‖,
and closes iff 2·Y_A·Z₂_A < (1−Z₁)². Factoring through b is the worst case where r and D²F[h,k] both lie along
the top input direction of A. Docs 794–797 show that direction is very special, so the factoring wastes most of b.

## 2. Low-rank structure of A = (I−M)⁻¹ (complement of the deflated modes)
Every Arnoldi/power run had one dominant singular value and a fast-dropping tail:
| run | σ₁ | σ₂ | σ₃ | σ₄ | σ₅ |
|---|---|---|---|---|---|
| marn (750 weights) | 3467 | 20 | 7 | 3.3 | 2.7 |
| marn28 | 272 | 12.6 | 10.2 | 6.1 | 4.6 |
| marnB (balanced) | 127 | 8 | 6 | 3.6 | 3.1 |
| marnC | 145 | 7.7 | 4 | 2 | 1.2 |
(These used the orthogonal deflation; the exact-deflation forward/adjoint pair — 2.4 / 383 — has the same shape.)
Mechanism: a single one-period gain channel (Hessenberg h₂₁ = 29–3344, all other subdiagonals ≲ 2), i.e.
M ≈ M_s + g·p qᵀ, so by Sherman–Morrison A = A_s + (g/κ)·A_s p qᵀ A_s, κ = 1 − g qᵀA_s p — exactly rank-one on top of A_s.

## 3. Split bound (rigorous, no norm change)
Write A = Σ_{i≤k} σ_i u_i v_iᵀ + A_k with ‖A_k‖ = σ_{k+1}. Then
  Y_A ≤ σ_{k+1}‖r‖ + (Σ_{i≤k} σ_i² (v_iᵀr)²)^{1/2} =: (σ_{k+1} + α_r)·‖r‖,
  Z₂_A ≤ σ_{k+1}Z₂ + sup_{h,k}(Σ σ_i² (v_iᵀD²F[h,k])²)^{1/2} =: (σ_{k+1} + α₂)·Z₂.
Closure ⇔ (σ_{k+1}+α_r)(σ_{k+1}+α₂) < (1−Z₁)²/(2Y₀Z₂) = 29.8   (Y₀=4e-5, Z₂=118, Z₁=0.47).
With k = 4 (σ₅ ≈ 3): need α_r, α₂ ≲ 2.4 each, i.e. the *σ-weighted* alignment of the residual and of the
quadratic term with v₁ must be ≲ 2.4/σ₁ ≈ 4e-3 (σ₁ ≈ 600 in the β=0.1 balanced norm).

## 4. What v₁ is (measured, no E applies)
- Y-dominated (0.93), large-scale: enstrophy/energy = 0.06–0.10 versus 14 for a random disc field; spread over m = 0..7.
- Not purely irrotational: its harmonic and rotational parts each have one-step gain ≈ 120.
- z₀ (strip) mass 0.12, almost all downstream: x ≥ 60: 0.068, x ≥ 90: 0.030, |y| ≥ 7: 0.082, x < 45: 0.001.

## 5. Why the alignments should be small (and what is still unproved)
- α_r: Y₀ is a truncation residual concentrated in the strip edge layers |y|≈8 and the far-field drift near x≈100 (doc 721),
  i.e. small-scale/edge content; v₁ is large-scale and disc-dominated. Cauchy–Schwarz on supports only gives
  α_r ≲ σ₁·0.08 ≈ 48 (useless); oscillation/scale separation must be used, which needs r as a vector.
- α₂: vᵢᵀD²F[h,k] = hᵀ H_{vᵢ} k, the Hessian of the scalar functional vᵢ·E — computable by second-order adjoint + Lanczos
  (the pending "certified sup for Z₂" task, now with vᵢ in place of the phase vector).

## 6. Concrete remaining computations (each cheap relative to the b runs)
1. Top-k singular triples of A on the exact complement (Lanczos on AᵀA, k≈4–5), balanced weights.
2. α₂ = sup over unit h of ‖(σᵢ hᵀH_{vᵢ}·)_{i≤k}‖ via second-order adjoint Lanczos.
3. α_r: assemble the strip/disc residual as a vector in E coordinates and take vᵢᵀr.
If α_r, α₂ ≲ 2.4 the budget closes at the current Y₀ — no resolution increase needed.
