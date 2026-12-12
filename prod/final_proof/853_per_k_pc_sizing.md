# 853 — Sizing a per-k preconditioner that keeps the wake mean flow (852): it does not fit this box

## The operator structure (gal_core.fields / _accum, gal_jac._lin_momentum)
Each k-block of J₀ has the form
  D_k = Σ_q w_q r_q · T_mᴴ(r_q) · [ikΩ + ν-terms (m-diagonal) + pointwise-in-θ products with the base (u_r, u_θ, ζ)(θ, r_q)] · E_m(r_q).
- The radial basis is m-independent (b.eval(r, d)).
- m enters only through the multipliers im and m² in E (ψ → u_r, u_θ, ζ, ζ′) and in the tests T.
- The base enters only through θ-pointwise products.

So D_k is "m-diagonal ∘ θ-diagonal ∘ m-diagonal" with dense radial coupling. That is exactly the setting for an Orszag-type low-order preconditioner: put the unknowns on the 353 θ-points, replace im and m² by a periodic finite-difference D₁ and D₂, keep the products exact (θ-diagonal) and keep the radial structure exact.

## Memory of that preconditioner
- The θ-stencil bandwidth of D_k_FD is 3: E uses up to D₂ (from m²p₁ in ζ′ and ∂θ in u_r), the products are diagonal, and the tests use D₁.
- That gives a periodic block-banded matrix with 177 × 177 radial blocks (n = 177).
  - Storage: 353 × 7 × 177² × 8 B (complex64) = **0.62 GB per k**.
  - Banded LU with the periodic wrap: **about 1.0–1.2 GB per k**.
- All harmonics k = 0..10: **11–13 GB**.
- The bad directions (852) occupy k = 3–9, so restricting to them still needs about 7–8 GB, with bm=1 for the rest.
- The cgroup is 6.3 GB. **It does not fit.** Factoring per application and discarding costs about 11 factorisations per 𝒜 application × about 40 outer iterations, which is hours per solve and impractical for GKL.

Extra complications that are not sized above:
- the inner zone (r < 8 carries only |m| ≤ 96, so the θ-grid is non-uniform across the zone edge);
- the r = R closure rows (m-space DtN; they would enter as a Woodbury correction, as in the current PC);
- the f32 accuracy at k = 0, which needs f64 (gal_pc's own note).

## Alternative sizes for comparison (per k, complex64)
| preconditioner | per k | all 11 k |
|---|---|---|
| bm=1 BLOCKTRI (current) | ≈ 0.26 GB (+closure) | 5.4 GB measured |
| m-band B = 16 (spectral) | 2.9 GB | 32 GB |
| m-band B = 40 (spectral, covers the defect per 852) | 7.2 GB | 79 GB |
| θ-FD block-banded LU (this note) | 1.0–1.2 GB | 11–13 GB |

## Conclusion
This box can build the cheapest correct per-k preconditioner one or two harmonics at a time, but not all at once.

**On a machine with ≥ 32 GB:**
- the θ-FD preconditioner (13 GB) runs as-is;
- with ≥ 128 GB, the straightforward spectral m-band B = 40 runs, with no new discretisation.

Either way, 852 shows the outer GMRES then only has to absorb the k-coupling defect (0.2–0.8 on the worst directions). That is the regime where GMRES converges in tens of iterations and a Woodbury deflation plus a KW-certified Z₁ becomes routine.

This is the precise hardware requirement for Z₁: **≥ 16 GB to run the θ-FD preconditioner (≈ 13 GB) on top of everything else, or ≥ 128 GB for the brute-force spectral band.** It replaces the vaguer "big machine" in 841 and 849.
