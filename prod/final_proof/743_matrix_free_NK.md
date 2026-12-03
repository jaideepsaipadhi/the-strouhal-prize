# 743 — Crushing the dense cost: a matrix-free NK with deflated Neumann inverse (≈ 3e4 columns → ≈ 1e3 period maps)

## Why 725 needs 3e4 columns
534 takes A = (I − M_N)⁻¹ as a **dense** inverse on the kept space P_N (κ_c ≈ 3.5, ≈ 3e4 dofs). So every column of M_N is computed, about
1.8e3 CPU-h. But NK needs only a linear operator A together with computable bounds on ‖A‖ (b) and Z₁ = ‖I − A(I − M)‖. A dense A is one
way to get those, not the only one.

## The construction
Let M be the period map (Schur Ψ, bordered for the phase). Two kinds of directions matter:
1. **Slow Floquet directions.** Multipliers |μ| ≥ ρ: the phase mode (μ = 1, handled by the border), the amplitude mode (μ ≈ 0.94, which gives
   ‖A_N‖ ≈ 17), and a few dozen wake modes. Compute right/left Schur vectors V, W by Arnoldi on M and M\*: r + oversampling period maps
   each way. Π = V(W\*V)⁻¹W\* is the (approximate) spectral projector, Λ = (W\*V)⁻¹W\*MV, and Q = I − Π.
2. **Everything else** is transported out of the disc and diffused. Here (I − M)⁻¹ is a convergent Neumann series once the transient has
   passed.
Define

  **A = V(I − Λ)⁻¹(W\*V)⁻¹W\* + Σ_{n=0}^{N−1} (MQ)ⁿ Q.**

If Π commutes with M exactly, I − A(I − M) = (MQ)^N Q. In practice

  **Z₁ = ‖(MQ)^N Q‖ + ‖E_Π‖·(1 + ‖A‖)**, with E_Π = MΠ − ΠM the commutation defect (a small r-dimensional computation).

All the norms are top singular values of products of M, M\* and the rank-r projector. They come from Lanczos with forward plus adjoint
period runs (728 has Ψ\*), as already done for m̃ (735/740).

| quantity | how | period maps |
|---|---|---|
| V, W, Λ | Arnoldi on M, M\* (r ≈ 50 + 20 oversampling) | ≈ 140 |
| Z₁ main term ‖(MQ)^N‖ | Lanczos, ≈ 25 matvecs × 2N | ≈ 50N |
| b = ‖A‖ | ‖V(I−Λ)⁻¹…‖ (r-dim) + Σ_n ‖(MQ)ⁿ‖ (by-products of the same Lanczos family) | ≈ 50N |
| Y₀ = ‖AF‖ | apply A to F: N + r | ≈ N |
| Z₂ (Γ, Γ\*, Φ\*) | Lanczos (532 route C, in vorticity L²) | ≈ 3 × 50 |
With N ≈ 8: **≈ 1e3 period maps** in place of 3e4 columns, a 30–60× reduction. That is ≈ 30–60 CPU-h, feasible on this machine in
pieces. There is also **no P_N truncation**: A acts on the whole discrete space, so 534's tail terms ‖P_TM‖ and ‖P_NMP_T‖ disappear
from Z₁. The discrete-to-continuum transfer stays where it already is (Lemma S, η_op, 704).

## The one thing that decides it
How fast does ‖(MQ)ⁿ‖ decay? 711's "power trick fails" was about an **a-priori certificate** for Mⁿ (wake production ≫ transport in the
energy estimate). This construction measures the actual operator. Material crosses the disc in ≈ 96/16.4 ≈ 6 periods, so once the slow
Floquet directions are deflated, (MQ)ⁿ should collapse after n ≈ 6–8, after a non-normal transient. Measuring ‖Sⁿ‖ in vorticity L² on the
disc-only map (no deflation yet) for n = 1, 2, 4 is running now. It bounds the transient from above.

## Measured: ‖Sⁿ‖ in vorticity L², disc-only period map (zero exterior data), no deflation
| n (periods) | σ₁ | σ₂ |
|---|---|---|
| 1 | 8.24 | 6.47 |
| 2 | 11.79 | 9.93 |
| 4 | **21.68** | **7.10** |
- At n = 4 a single direction separates (σ₁/σ₂ = 3.1) and keeps growing. That is a slow Floquet direction of the disc-only map, neutral or
  weakly growing without the exterior closure. It is exactly what the rank-r deflation V(I − Λ)⁻¹W\* is meant to take out.
- The rest (σ₂) is past its transient peak by n ≈ 2 and decays slowly: 9.93 → 7.10 over two periods, ≈ 0.85 per period. If that rate holds
  after deflating a few more slow directions, Z₁ = ‖(MQ)^N‖ < 0.3 needs N ≈ 20–25.
- Cost at N = 24: Lanczos ≈ 25 × 2N ≈ 1.2e3 period maps for Z₁, similar for b, plus ≈ 140 for Arnoldi. **≈ 2.5e3 period maps
  (≈ 0.1–0.15 CPU-h each, coupled) ≈ 250–400 CPU-h**: 5–7× cheaper than 1.8e3, not 30–60×.
- The rate 0.85 is set by whatever is not deflated. Deflating r ≈ 50–100 directions instead of 1 is cheap (Arnoldi, ≈ 2r maps) and should
  steepen the decay. Measuring σ₂…σ_k of Sⁿ (Lanczos k ≈ 20) and the leading Floquet multipliers comes next. It fixes N and r, and with
  them the real cost.

## Measured: leading Floquet multipliers of the disc-only period map (floq.py, ARPACK k = 24, 33 min)
|μ| = 0.9937, 0.9817, 0.9643, 0.9572, 0.9417, 0.9143, 0.8825, 0.8468, 0.8079, 0.7902 (×2), 0.7663, 0.7226, 0.6819 (×2), 0.6774,
0.6456 (×2), 0.6420, 0.6313, 0.5849, 0.5827 (×2), 0.5796.

**Reading.**
- There is no clean gap. The slow multipliers form a dense band, which is what transport through the disc looks like.
- Deflating r = 24 leaves ρ ≈ 0.58 per period. With the transient (σ ≲ 10), ‖(MQ)^N‖ < 0.3 needs **N ≈ 7**. That is much better than the
  N ≈ 24 of the undeflated estimate.
- Cost at r ≈ 30, N ≈ 7:
  - Arnoldi on M and M\*: ≈ 2·(30 + 40) ≈ 140 maps;
  - Z₁ Lanczos: 25·2N ≈ 350;
  - b: ≈ 350;
  - Z₂: ≈ 150.
  Total ≈ **1e3 coupled period maps ≈ 60 CPU-h**, against 1.8e3: **≈ 30× cheaper**. That is feasible on this machine in ~1.5 days of
  wall time, or 30 min on a 128-core node.
- **The catch is b.** The deflated block costs ‖(I − Λ)⁻¹‖ ≥ 1/(1 − μ_max). The disc-only map has μ = 0.9937 and 0.9817, i.e. 160 and 55.
  That is far above the b ≈ 9–17 budget (amplitude mode 0.94). These are the disc-only (zero exterior data) multipliers, though. The
  coupled Ψ has the exterior closure and its own spectrum: phase μ = 1 is handled by the border, the amplitude mode is 0.94 (523/524).
  Whether the coupled band also has unbordered multipliers above 0.95 decides b. That is the first thing to compute: Arnoldi on the
  coupled Ψ (cpladj period map), ≈ 100 period maps.
