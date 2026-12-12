# 854 — Math attack on the memory wall: low order in BOTH directions; the per-k preconditioner becomes a 2D sparse problem (≈ 0.1–0.2 GB per k)

853 kept the radial structure exact, so its blocks were dense 177×177 and it needed 11–13 GB. The memory is entirely in that choice. The Orszag principle applies in r as well.

## Strong form behind each k-block
gal's unknowns are streamfunction coefficients ψ_{k,m,j} (m-independent radial basis φ_j). The tests are the Stokes-paired curls of the same basis (gal_core._accum: rows = ∫ (F_r A_r* + F_θ A_θ*) 2πr dr). After one integration by parts, the rows of D_k are the radial moments of the scalar linearised vorticity equation
  𝓥_k ψ := ikΩ ζ[ψ] + U₀·∇ζ[ψ] + u[ψ]·∇Z₀ − ν∇²ζ[ψ],  ζ[ψ] = −∇²ψ,
(fourth order in ψ, with the time-mean base U₀, Z₀) against the test family. In operator form:
  D_k = Gᴴ W 𝓥_k E,
where E maps coefficients to grid values and Gᴴ W is the weighted test moment.

## The preconditioner
On the tensor grid (θ_j, r_q), j = 1..353, with r_q the gal radial quadrature points (Gauss, clustered at r = 1):
- 𝓥_k^FD = second-order periodic finite differences in θ and second-order non-uniform finite differences in r. ∇² is a 5-point stencil, ∇⁴ = ∇²∇² is 13-point, and the products with U₀ and Z₀ are diagonal on the grid (exact base values).
- Wall: ψ = ψ_r = 0 at r = 1.
- Outer edge r = R: the closure enters in m-space, as in the current PC (m-local part plus Woodbury). It isn't needed for the interior equivalence.
- P_k = E⁺ (𝓥_k^FD)⁻¹ (Gᴴ W)⁺.
  - E⁺ is a per-m radial least-squares fit (353 blocks n × n_q, explicit and cheap).
  - (Gᴴ W)⁺ is a per-m radial Gram solve (353 blocks n × n).
  - Both are m-diagonal and exact: no truncation in m.

**Every m-coupling of the wake mean flow is kept exactly**, because it is a pointwise product on the grid. That is precisely what bm=1 dropped (852).

## Why P_k D_k is spectrally close to I
Standard finite-difference/spectral equivalence (Orszag 1980; Canuto–Hussaini–Quarteroni–Zang ch. 4). For the elliptic part (ikΩ∇² + ν∇⁴) the eigenvalues of P_k D_k lie in [1, (π/2)⁴] in θ and in a similarly bounded interval in r on Gauss-clustered grids. For the advective part the symbol ratio sin(mh)/(mh) is 0.92 at |m| = 40 and 0.69 at |m| = 80 (h = 2π/353). At |m| ≳ 120, ν m⁴/r⁴ dominates advection. So spec(P_k D_k) sits in a bounded region of the right half-plane, away from 0. That is the opposite of the winding cloud in 849.

The remaining defect of the full J is then:
- the k-coupling (0.2–0.8 on the worst directions, 852), and
- the equivalence spread above.

Both are what outer GMRES absorbs in tens of iterations.

## Memory
- Unknowns per k: 353 × n_q. With n_q ≈ 180, N ≈ 64k complex. 13-point stencil.
- Nested-dissection LU of a 2D 13-point operator: about 30–60 nnz per unknown × log₂ N ≈ 3–6 M nnz × 16 B (complex128) ≈ **50–100 MB per k**.
- With the per-m E⁺ and Gram factors (353 × 177² × 16 B ≈ 180 MB, shared across k): **all 11 harmonics ≈ 1–1.5 GB, in complex128, with no f32 accuracy issue at k = 0.**
- Factor time: a 2D sparse LU at 64k is seconds per k.

That is a factor of about 10 below 853 and about 5 below the current bm=1 PC.

## What can go wrong (to test first, on k = 5, where the bad modes sit)
1. Advection-dominated stability of centred finite differences: the cell Péclet number |U|h/ν with h_θ = r·0.0178 is about 22 at r = 48. Centred differences at Péclet > 2 can produce spurious oscillations. That is harmless for a *preconditioner* as long as 𝓥^FD is invertible and spectrally equivalent. If not, use upwinding, which keeps the mean-flow coupling and adds a mild viscous error.
2. The inner zone (r < 8, |m| ≤ 96): E⁺ and Gram are per-m and zone-aware. On the grid, restrict the θ-resolution in the inner zone, or just use the full 353 points (the extra modes are filtered by E⁺).
3. The test: build P₅ and run GMRES on J₀ restricted to k = 5 against the bm=1 baseline (852c: 0.60 after 120 iterations). If P₅ gives ≲ 1e-6 in ≲ 30 iterations, build all k, then the outer solve on full J, then GKL and Z₁ (827-style).
