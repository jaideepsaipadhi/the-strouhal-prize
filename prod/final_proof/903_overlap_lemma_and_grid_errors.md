# 903 — Overlap lemma proved for shared velocity data; two defects in the outer coupling fixed; both grid errors measured

> **Superseded (905).** §§1–2 (overlap lemma, ring problem) are correct as far as they go but no longer needed; see the transmission lemma of 905.

> **Update (904).** The allowed Y is 1.9e-4 once δΩ·∂_t and the feedback leaks are counted, so the margin of 2.8 / 2.2 below is too high; the same orbit gives 2.0. The inner grid error with all 16 harmonics is 5.7e-5, not 8.0e-5. The orbit has moved to the finer grid g6.

Numbers are floating point unless a proof is given. Sections 1–5 use the g5 orbit of 902; §6 gives the new one. Norms: 897, 901.

## 1. Overlap lemma
902 needs this: if the inner and the outer flow share data on the two edges of their overlap, they are the same flow there.

**Lemma O.** Let A = {R − L < r < R}. Let u, w be T-periodic, smooth, divergence-free solutions of the Navier–Stokes equations in A, with single-valued pressures, and u = w on both circles. Let σ be the supremum over A and t of the largest eigenvalue of −½(∇w + ∇wᵀ). If

  σ < ν(π²/L² − 1/(4(R − L)²)),

then u = w in A.

*Proof.* δ = u − w vanishes on ∂A and satisfies ∂_tδ + u·∇δ + δ·∇w − νΔδ + ∇p = 0. Test with δ and integrate over a period. The time derivative vanishes by periodicity. ⟨u·∇δ, δ⟩ = 0 because div u = 0 and δ = 0 on ∂A. ⟨∇p, δ⟩ = 0 because p is single-valued. Hence ν∫‖∇δ‖² = −∫⟨δ·∇w, δ⟩ ≤ σ∫‖δ‖². For a function vanishing on both circles, put f = r^{−1/2}g in each angular mode; then ‖∇f‖² ≥ (π²/L² − 1/(4(R − L)²))‖f‖². So δ = 0. ∎

The lemma is nonlinear, covers all times and harmonics together, and needs no smallness of δ.

**The orbit satisfies it** (`overlap.py`, R = 48, 96 time samples):

| L | σ (all times) | ν·λ₁ | ratio |
|---|---|---|---|
| 1.5 | 0.046 | 0.176 | 0.26 |
| **2** | 0.046 | 0.099 | **0.47** |
| 2.5 | 0.047 | 0.063 | 0.74 |
| 3 | 0.047 | 0.044 | 1.07 |

So the overlap must be at most about 2.5 wide. The present code uses 12 (x from 36 to 48). The proof should start the outer flow at r = 46.

## 2. The solver's own outflow rows
The inner problem does not impose velocity at r = 48. It imposes the two closure rows A and B. Then δ satisfies δ = 0 on r = 46 and the homogeneous rows at r = 48, and the energy argument has boundary terms I cannot sign. So I checked the linearised ring problem numerically (L = 2, orbit as coefficient, symmetry class of the orbit; `ringrows.py`, `ringcoupled.py`). Gain from force to velocity in L²:

| | velocity data at 48 | closure rows at 48 |
|---|---|---|
| k = 0 | 2.7 | 550 |
| k = 1 | 2.6 | 35 |
| k = 2 / 3 | 1.3 / 1.1 | 9 / 8 |
| k ≤ 2 coupled through the street (M = 32) | 2.6 | 220 |

- The velocity column agrees with Lemma O.
- The row version is **invertible**, with a much larger gain. At M = 24 coupling the harmonics changes little (92 coupled, 108 for k = 0 alone).
- k = 0 at M = 24, 48, 96 gives 108, 499, 547, so the gain is close to converged only at M = 96.
- Since δ is small a priori (the flows agree to about 1e-5 there), invertibility of this small problem is enough to force δ = 0. **To make it a proof, the ring problem needs an interval enclosure.** That is a small computation next to the main one.

Without the symmetry class, k = 0 has a nearly free mean swirl (gain 2.3e3).

## 3. Outer solver: two defects, both fixed
**(a) Kink in the side data.**
W's side data switched abruptly at r = 48 from far-field to inner values. They are now blended over r ≈ 43.5–47 (`couple.py`, LATBLEND). Largest difference 20/40 against 22/44 in 42 < x < 48:

| | before | after |
|---|---|---|
| ψ₁ | 6e-6 | **1e-7** |
| ω₁ | 1e-6 | 1e-6 |

- ω₁, ω₂, ω₃ fall about 10× per refinement step (16 → 22: 2e-5; 20 → 22: 2e-6).
- The far-field moments of ω₁ change by 2.2e-7 (|m| = 1) and 2.2e-9 (|m| = 3) from 20/40 to 22/44.

This cleaned the fields but **not** the boundary data: 20/40 → 22/44 still moved the orbit by 6.4e-5 (6.1e-5 in 902). So the suspicion in 902 was not the main cause.

**(b) Linear interpolation of the phase.** Solving for the k = 0 and k = 1 parts separately showed that 98 % of that change came from k = 1. W's own ψ₁ and ω₁ were converged. The error was added on reading ψ₁ off at r = 48: the phase Φ(x) was interpolated linearly between grid nodes. That gives an error of about 1e-6 in ψ₁, but much more in ∂_rψ₁, and it depends on the grid. Φ has a closed form (it agrees with W's phase to 7e-11), which is now used.

| 20/40 → 22/44 | g_A (weighted by 1/|m|) | orbit change (ℓ¹) |
|---|---|---|
| before (b) | 3.2e-6 | 6.4e-5 |
| after (b) | **6.4e-8** | **7.8e-6** |

Most of what is left is in |m| > 129, where the mean-flow data are at the noise level of W's grid.

## 4. Inner grid error, measured
New grid g6: 12 wall cells (was 10), order 11 (was 10), wake functions (18,80,1.2) and (18,104,1.2). Both grids were solved with K = 6 and the same boundary data. Distance g5 → g6:

| | |
|---|---|
| ℓ¹ norm of 897 | **8.0e-5** |
| ℓ² parts: velocity / vorticity / ∇vorticity | 1.8e-5 / 1.3e-5 / 2.2e-5 |
| δΩ | −2.1e-7 |

899 estimated 9e-5 to 1e-4, so the estimate was fair. This is a difference between two grids: it leaves out g6's own error and harmonics above 6. The wall (r < 2) carries most of the ∇vorticity part.

Memory: `pc.py` kept about 1 GB of assembly lists alive, and the solver kept the block matrices only for refinement; both are gone (`PCLEAN=1`), which is what made g6 fit.

## 5. Feedback Γ re-measured
Unit inputs, repaired quadrature and smooth side data (before fix (b), which cancels in the difference to first order):

| input | ‖T·‖ | on U | on V | off span |
|---|---|---|---|---|
| U | 0.54 | **−0.53** | 0.03 | 0.10 |
| V | 0.09 | −0.08 | 0.01 | 0.04 |
| k = 0 blob at x = 44 | 0.21 | 0.19 | 0.00 | 0.08 |

**Correction to 902.** I read a feedback of −0.8 to −1.1 on U from two wake directions. That was wrong: U itself gives −0.53, as in 900. The excess came from the off-span part of those directions, which feeds into U with a coefficient of about 1. Consequences:
- The slow-mode factor is 0.65, or 0.73 with 10 % allowance. The 0.55 line of the table in 902 must not be used.
- For the gluing bound, the whole U-row of T must be inverted, not just its entry on U. The part of T that returns off span{U, V} stays at or below 0.15 in all directions tried.

## 6. Budget
Re-matched after the fixes (two more outer solves, one more Newton solve). Orbit: Ω = 0.383160445, stored in data/session_894/orbit_g5_K16.npz.

| | ℓ¹ |
|---|---|
| inner grid (§4) | 8.0e-5 |
| outer grid (§3) | 0.8e-5 |
| matching | 0.7e-5 |
| **total Y** | **9.5e-5** |
| allowed (902, factor 0.73): second gain 745 / 1380 | 2.7e-4 / 2.1e-4 |

**Margin 2.8, or 2.2 with the conservative second gain.** For the first time every term of Y is measured rather than estimated. Not included: harmonics above 6 in the grid comparison, g6's own error, the wake model in 901's tail numbers, δΩ·∂_t, and the gain beyond U and V.

## 7. Next
1. Third singular value in the new norm, and Z₀ on g5 with Γ.
2. The inner grid is again the largest term: solve on g6, or add wall cells.
3. Ring problem of §2 with an outer flow starting at r = 46.
4. Then the interval enclosures.
