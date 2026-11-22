# 487 — Making the counts rigorous: rounding and quadrature, item by item

The certified counts (464, 465, 486) are inertia statements: #{eig(A) < θ} = N̄, for A of dimension n ≤ 3310. Two error sources separate the computed matrix Ã from the exact Galerkin matrix A.

## 1. Rounding (eigensolver plus assembly arithmetic)

LAPACK's symmetric eigensolver is backward stable. The computed eigenvalues are exact for some Ã + E with ‖E‖₂ ≤ c n u ‖Ã‖₂, where u = 2^{−53} and c is a small constant (Higham, §8.7, with c ≤ 10 in practice).
- n = 3310 and ‖Ã‖ ≤ 30 (ν μ_max on the head), so ‖E‖ ≤ 10 · 3310 · 1.1e-16 · 30 ≈ 1.1e-10.
- The assembly is matrix products of the same size: the same order, ≤ 1e-10.

By Weyl's inequality, the count is unchanged if no computed eigenvalue lies within 2e-10 of θ. The tightest gap found is 0.1051 against θ = 0.1050, a gap of 1e-4. **So rounding is certified, with a margin of about 10⁶.** No interval linear algebra is needed. It suffices to record the gap, which cert_near already prints.

## 2. Quadrature

**Head matrices (cert_near).**
- The radial integrands are (polynomial in z) × r^{±k} with k ≤ 2. The r^{−2} part is analytic on [1, b], with a pole at r = 0. Its Bernstein ellipse parameter for [1, 15] is ρ = 1.15 + √(1.15² − 1) ≈ 1.72.
- So the error of NV + 200 Gauss points is ≤ (64/15)·M_ρ·ρ^{−2(NV+200)}, with M_ρ the maximum on the ellipse. That is about 1e-40: negligible.
- **The weak point is the strain potential.** s_env is piecewise constant on cells, so integrating it against polynomials with global Gauss nodes is **not** exact.
- **Fix:** per-cell Gauss rules. Use G-point Gauss on each cell with G ≥ (deg + 1)/2, which is exact for the polynomial part. The analytic part has its own Bernstein bound per cell. This replaces `sbq = sbar(cell(r))` at global nodes by a cell-split quadrature. It is a code change in cert_near and tail_k: about 30 lines, no new mathematics.

**Angular direction.**
- Head functions are band-limited to |m| ≤ 77. The θ-envelope is a step function with 512 bins.
- The products need its exact Fourier coefficients ŝ_n for |n| ≤ 154. These come in closed form from the bin values, ŝ_n = Σ_b s_b (e^{−inθ_{b+1}} − e^{−inθ_b}) / (−2πin), instead of an FFT of samples, which aliases.
- That is a one-line replacement for `np.fft.fft(Sg, axis=1)/NT`.

**Mid field.** As 467: exact Gauss-node field values plus analytic Biot–Savart. It is built with the integrator's kernels.

## 3. The strain envelope itself (465)

It is rigorous up to float rounding in the FFT grid evaluation. FFT rounding error is ≤ c log₂(N) u Σ|coefficients| ≈ 1e-14 relative. That is absorbed by inflating the envelope by 1e-12, which is free.

## Status after this doc

| item | status |
|---|---|
| rounding in all counts | **[P]**, by the gap argument above |
| per-cell radial quadrature for step envelopes | [C], code |
| exact angular step coefficients | [C], code |
| mid-field kernels | with the integrator |

The remaining certificate-side work is then entirely: (a) the two quadrature code changes, (b) the optional pressure-matrix assembly, and (c) the validated integrator.

## Done: both quadrature changes in cert_near.py (CELLQ = 1, the default with SUPS)

- **Radial:** per-cell 14-point Gauss on the 199 envelope cells for every envelope-weighted integral (tail S₁, S₂ and the head coupling).
- **Angular:** exact Fourier coefficients of the 512-bin step envelope, with NT = 4(M+2).

Rerun on r < 15 at δ = 0.1: **N̄ = 209** (unchanged). The lowest eigenvalue is −0.364; the next one above the threshold 0.1050 is now **0.1065**, so the gap is 1.5e-3, far above the 2e-10 rounding bound. The count is certified modulo the residual quadrature remainder of the smooth factors (the Bernstein bound per cell, analytically ≪ 1e-10) and the tail-check matrices, which use the same per-cell rule.
