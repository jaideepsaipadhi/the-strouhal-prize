# 848 — Production J_gal solves with the bm=1 BLOCKTRI f32 PC: it fits, but it does not converge

Before Z₁ = ‖I − 𝒜·DF_true‖ can be measured, some 𝒜 has to apply J⁻¹ to arbitrary vectors.

Test (scripts/gal/gm1.py, gm1r.py): GAL_PC_BLOCKTRI=1, bm=1, f32, NATURAL order, production size, orbit R48M176d, GAL_R=48, GAL_BC_M0=DTN.

| | |
|---|---|
| PC build | 114 s, **peak RSS 5.37 GB** (fits under the 6.3 GB cgroup) |
| random unit b, GMRES restart 60, 200 its (703 s) | true relative residual **0.90** |
| b = uncoupled residual direction, restart 60, 80 its (287 s) | **0.10** |

So the 715/gal_newton "convergence" with this PC was inexact Newton with a loose forcing term, not accurate solves. For arbitrary right-hand sides (which a singular-value estimate of I − 𝒜·DF needs), the PC leaves a large unresolved subspace, consistent with 839: dropping the k↔k′ coupling misses the transient-carrying directions.

Consequences:
- An 𝒜 built as "GMRES on J with this PC" is not contracting on this box at production size. Z₁ cannot be measured here at production size.
- Remaining routes:
  1. **Big machine:** f64 bm=1 PC with k-coupling kept (block-cyclic in k), or plain sparse LU of the full J (n = 573,643). Then GKL for the top singular triples of J⁻¹, Woodbury deflation, and the KW certificate as in 827.
  2. **Reduced size here** (6,10,120,10,…,Z8.0:64, about 3.3 GB PC): this needs a new orbit and a new Γ at that size (about 1 day). The truncation to production then goes into Y.
  3. **Keep the Floquet A as 𝒜** and measure only the coupling increment ‖A·E_rows·[Γ|g_Ω]‖ (Γ is now available). That needs a space-time ↔ Floquet transfer map, which hasn't been written.
