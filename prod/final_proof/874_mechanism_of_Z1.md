# 874 — Mechanism of the Z₁ obstruction: inexactness amplified by the Oseen non-normality, not k-coupling, not precision

Test vector: v = the top H¹ right-singular vector of I − PJ (873; P alone, inner band bm = 8). Ratios use the density |u|² + |ω|² (wnorm*.py). It reproduces 871's number: 149.5.

| test | ‖(I − P·Op)v‖ / ‖v‖ |
|---|---|
| Op = true J (k-coupled, phase row on) | 149.5 |
| **Op = J₀ (time-mean base only, k-diagonal)** | **148.5** |
| J₀, inner LU in f64 instead of f32 (only k = 0, 1 loaded) | 148.5 |
| inner band bm = 16 or 24 (fresh k = 1 build) | OOM, not measured |

Radial energy fractions over the bands r = 1–2, 2–4, 4–8, 8–16, 16–48:
- v: 0.00, 0.00, **0.50**, **0.50**, 0.00 (k = 1, |m| 3–40).
- (I − PJ₀)v: 0.004, 0.016, 0.044, 0.14, **0.80**.

**So the 150 is not the harmonic coupling and not floating point.** It is already there for the time-mean operator at a single harmonic. A k-diagonal block PC that is "almost exact" (its only approximation is the inner-zone m-truncation and the non-probed part of A21; GMRES converges per k in about 100 its, 859) leaves an error that the advection-dominated mean-flow (Oseen) operator **transports and amplifies downstream**. An input at r = 4–16 produces an error at r = 16–48 about 150 times larger in H¹.

## Quantitative requirement this implies
Z₁ = ‖I − 𝒜J‖ = ‖𝒜(𝒜⁻¹ − J)‖ ≈ ‖J⁻¹‖ · ‖𝒜⁻¹ − J‖ when 𝒜 ≈ J⁻¹. With ‖J⁻¹‖_{Y→X} of order 10²–10³ (the Oseen/Floquet transient gain: Floquet σ's 666/328 in the earlier A, and 150 here per block), a contracting 𝒜 needs its implied operator 𝒜⁻¹ to match J to **≲ 0.1–1% in operator norm**, uniformly. Any block truncation (m-band, unprobed couplings, coarse/deflation approximations) at the 1–10% level is amplified to O(10–100).

## Weighted norms do not rescue it
Exponential streamwise weights e^{−βx} on the same v:
- β = 0.02 → 89, 0.05 → **64**, 0.1 → 196, 0.2 → 642.
- Upstream weights (β < 0) are worse: 277 … 1.6e4.

The best weight is about 2.3×. Beyond that the exterior Z₂ cost (e^{βR}) dominates anyway.

## Consequence
An NK proof at this resolution needs an 𝒜 that is **numerically the exact inverse** (block-exact to ≲ 0.1%) of the k-coupled near-field Jacobian, not a preconditioner in the GMRES sense. Concretely:
- an exact (all-m) inner block, an exact outer block, an exact interface, and exact k-coupling at low k;
- equivalently, a direct factorisation of the reduced, k-coupled J, or iterative refinement to that accuracy with the norm-controlled certificate (𝒜 = (I − (I − P J)^N)·J⁻¹-type, N ≈ log(150)/log(1/ρ) with ρ the *norm* contraction of the iteration, which is > 1 here).

On this box, a fresh per-k build with the inner band raised to bm = 16 already OOMs. The k-coupled exact factorisation (872) is the requirement.
