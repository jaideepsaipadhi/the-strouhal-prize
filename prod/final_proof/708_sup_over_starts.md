# 708 — Can sup_s‖U(T,s)‖ be had without K extra start times? Structural attempts fail; the adjoint pass is the right investment

Need: M_T = sup_{0≤s≤T}‖U(T,s)‖ (Lemma S uses U(T, r_k) on a chunk grid of ~51 points; the bootstrap covers the gaps with e^{1.05Δs}).

## Attempts
1. **Periodic conjugacy.** Ψ_s = U(s+T,s) = U(s,0)Ψ₀U(s,0)⁻¹ and U(T,s) = U(T,0)U(s,0)⁻¹. Both need U(s,0)⁻¹, which is
   ill-conditioned (stiff damped modes give enormous norms). Useless.
2. **Fewer starts, bigger gaps.** K = 4 (Δs = 4.1) has gap factor e^{4.3} ≈ 74, so M_T ≲ 7e2 and η ≤ 8e-7: Radau H ≈ 0.02 (×13 per period).
   K = 8: ×4 starts, ×4 stepper. About the same total. **No gain.**
3. **Defect correction instead of M_T.** The remainder bound needs ‖ẽ(t)‖ operator-level at every t. With crude M₀ that gives
   82²M₀²η² ≤ 0.05, i.e. η ≤ 1e-10. With computed ẽ it needs dense error matrices at every t (storage N²×164). **Dead.**
4. **R3 restriction.** The starts only need the low subspace (the tail contracts by energy), and that is already in the 900 CPU-h estimate.

## The adjoint pass
‖U(T,s)‖ = ‖U(T,s)*‖. U(T,s)* for **all** s comes out of **one** backward sweep of the discrete adjoint from T: columns of the adjoint state
at each step n give Ũ(T,t_n)* on the dense basis. Per column: one backward period. Bootstrap cost ×1 instead of ×4–5.
Total ≈ 5.9e3 columns × (forward 104 s + adjoint 104 s + flush 9 s) ≈ **360 CPU-h** (from 900). For the norm only, the adjoint also gives
sup_s‖Ũ(T,s)‖ by power/Lanczos on Ũ(T,s)Ũ(T,s)* (a few dozen forward+adjoint pairs per s), and with R3 a dense SVD at s on the grid.
What the discrete adjoint of one SDC step needs (each step is linear, y_{n+1} = S_n y_n):
- implicit(·, d)*: band Cholesky solves are symmetric. The boundary rows (pivot/fill, Oseen Sherman–Morrison, ab_sub)
  are rank-one or low-rank corrections, each with an explicit transpose.
- Fexp*: pseudo-spectral products with the base harmonics (FFT, pointwise multiply, FFT⁻¹, band matvec), each with an explicit
  transpose; the explicit OSEEN m±1 boundary coupling is a small matrix.
- The SDC sweep is a fixed linear recurrence over nodes: reverse it (standard reverse-mode accumulation of the node stages).
Validation: ⟨S_n x, y⟩ = ⟨x, S_n* y⟩ to 1e-13 on random pairs.
**Plan:** write the adjoint step in libdisc (≈ 1 day of careful code), validate by the inner-product test, then measure
sup_s‖Ũ(T,s)‖ on the R3 subspace. That number decides H and closes the rigour of the integrator.
