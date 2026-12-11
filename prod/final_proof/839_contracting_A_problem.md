# 839 — The contracting 𝒜 for space-time NK: bm=0 hopeless, bm=1 only at reduced size

1. **Deflation of I − P₀J (bm = 0) is not viable.** Arnoldi out to 100 steps: *every* Ritz value has |λ| > 1. The top ones are stable at 142, 118, 94, 81 (pairs), and the count above 1 grows one for one with the Krylov dimension. The unstable set is at least in the hundreds. A recycled deflation space of that size (n = 573,643, 4.6 MB per vector) is several GB, and its completeness can't be certified.
2. **bm = 1 PC memory** (gal_pc.pc_memory_gb):

| size | f64 | f32 |
|---|---|---|
| 6,10,176,10,G8:2:24:3,Z8.0:96 (production) | 7.61 GB | 4.94 GB (OOM in practice, 831) |
| 6,10,128,10,…,Z8.0:96 | 6.19 | 4.00 |
| 6,10,176,10,…,Z8.0:64 | 6.79 | 4.42 |
| 6,10,120,10,…,Z8.0:64 | 5.14 | **3.33** |

   And even bm = 1 is not known to make I − PJ contracting: gal_newton needed 38 GMRES iterations with it.
3. **Why, structurally.** Lemma 1 (832): ‖DF_st⁻¹‖ ≳ σ₁(Floquet A) · propagator transients. The space-time inverse has a few huge singular values, the space-time image of the Floquet 666/328/283/152/89. Any cheap block preconditioner misses them, and they show up as many large eigenvalues of I − PJ, because P is also wrong on the transient-carrying k-coupling.

So the natural contracting 𝒜 is *P plus a low-rank correction along J⁻¹'s top singular subspace*. The singular subspace of J⁻¹ (equivalently the bottom singular subspace of J) is now computable, since J, Jᵀ, P and Pᵀ all exist: run GKL on J⁻¹, using GMRES solves with J and with Jᵀ (preconditioned by P and Pᵀ, about 40 its × 3–6 s ≈ 2–4 min per solve).
- With k ≈ 10–30 directions, 𝒜 = P + V(Σ⁻¹ − VᵀPU)Uᵀ-type (Woodbury on the dominant pairs).
- Z₁ = ‖I − 𝒜J‖ is then certified by the 827-style random-start KW bound.

Next: GKL on J⁻¹ (inner GMRES both ways) to get the top ~10 singular triples and see whether the space-time σ's mirror the Floquet ones.

## Addendum: with bm = 0 you can't even solve with J
Right-preconditioned deflated GMRES (gal_newton.gmres_defl, restart 200) on J s = R(x̄) with the bm = 0 PC: after **400 iterations (22 min), relative residual 0.61**. So the GKL-on-J⁻¹ plan above can't run with bm = 0 either. Every space-time inverse operation (Y = ‖J⁻¹R‖, the J⁻¹ singular subspace, any 𝒜) needs at least the bm = 1 PC, which gal_newton converged with in 38 iterations. That PC needs:
- production size on a box with ≥ 12–16 GB (7.6 GB f64 plus Krylov workspace); or
- a reduced size at f32 (6,10,120,10,…,Z8.0:64: 3.3 GB). NK would then run at that resolution, with the truncation to production pushed into Y and the tail estimates.
