# 706 — Lemma S (V′-forcing → energy, through M_T) with explicit constant 82, and what it demands of the stepper

## Setting
The error of a numerical trajectory solves e′ = A(t)e + f, with f the weak-form defect. Norms:
‖u‖_V² = ‖u‖_E² + ν‖∇u‖² (the norm of M + νA in disc_norms), ‖f‖_{V′} its dual (measured in 701–704).
Energy identity (530): ½ d/dt‖e‖² ≤ σ‖e‖² − ν″‖∇e‖² + ⟨f,e⟩, with σ = sup S_eff ≤ 1.05 and ν″ = ν/2 left after Hardy.

## Lemma S
⟨f,e⟩ ≤ ‖f‖_{V′}(‖e‖ + √ν‖∇e‖) ≤ ½‖f‖² + ½‖e‖² + (ν″/1)‖∇e‖²·½ + (ν/(2ν″))‖f‖², with ν/ν″ = 2. Hence
  d/dt‖e‖² ≤ (2σ + 1)‖e‖² + 3‖f‖²_{V′}.
On a chunk of length ε from zero data: ‖e‖ ≤ e^{(σ+½)ε}(3∫_chunk‖f‖²_{V′})^{1/2}.
Superpose chunks: e(T) = Σ_k U(T, r_{k+1})ẽ_k, and use Cauchy–Schwarz over the T/ε chunks:
  **‖e(T)‖_E ≤ M_T·√3·e^{(σ+½)ε}·√(T/ε)·(∫₀^T‖f‖²_{V′})^{1/2}.**
Choose ε = 1/(2σ+1) = 0.32, so e^{½}/√0.32 = 2.9. With ‖f(t)‖_{V′} ≤ η_op‖x‖ (operator-level relative defect):
  **‖U(T,s) − Ũ(T,s)‖_{E→E} ≤ √3·T·2.9·M_T·η_op ≈ 82·M_T·η_op** (T = 16.4).
Same with s ≠ 0. This is the bootstrap of 704 in closed form:
  M_T ≤ m̃ + 82·M_T·η_op ⇒ **M_T ≤ m̃/(1 − 82 η_op)** (with the gap factor e^{1.05Δs} on m̃).

## Demand on the stepper
The NK use needs ‖Ψ − Ψ̃‖ ≲ 0.05 (b ≈ 9.4, 14× margin), i.e. 82·M_T·η_op ≤ 0.05:
| M_T | required η_op | Lobatto-5 H giving it (η ≈ 5e-4·(H/0.1)², 702) | step cost vs production |
|---|---|---|---|
| 10 | 6e-5 | H ≈ 0.035 | ~6× (×3 steps, ×2 per step for M=5) |
| 30 | 2e-5 | H ≈ 0.02 | ~10× |
| 100 | 6e-6 | H ≈ 0.011 | ~18× |
Production SDC (Lobatto 3, η ≈ 2e-3 at H = 0.1) is ~40× too coarse even for M_T = 10.

## How to buy η_op cheaply: the order reduction is the target
η scales like H² because of stiff order reduction (702–703). Lobatto IIIA-type collocation has stage order M only for the
non-stiff part. A **stiffly accurate, L-stable** collocation (Radau IIA, M = 3: order 5, stage order 3; the SDC machinery is
unchanged, only τ, Q, QD and dv change) removes most of it in the stiff modes. The stiff components are then slaved at stage
order. Expected η ≈ 5e-4·(stiff part reduced by (λH)^{-1} per order) → ~1e-6 at H = 0.1. That would meet the M_T = 100
column with no extra steps. **Test next:** mksdc with Radau IIA nodes (right endpoint, τ_M = 1, no τ = 0 node), same
defect pipeline.
