# 836 — Jᵀ for the space-time Galerkin system: what has to be built

Status after 830–835. Every route to Z₁ on the Floquet model hits the interface wall (834). Its amplification is genuine non-normal growth, with no invariant to quotient out (835). The only interface-accurate object is the gal space-time system (residual 1.9e-6, exact J·v in 2.5 s), and NK on it needs **Jᵀ** (831). Here is what Jᵀ requires, read off gal_jac._jac_array_raw.

J·v at production size (zone Z8.0:96, enriched G8:2:24:3) is
  dR = Mask_zone ∘ Rows_BC ∘ [ k0-identity + Σ_chunks Accum_q ∘ LinMom_q ∘ Fields_q ] (dc), then pack + phase row.

| piece | linear map | adjoint |
|---|---|---|
| Fields_q (basis eval, 4 derivatives, then _derive) | tensordot with E_d(r_q) plus diagonal-in-m multipliers | tensordot with E_dᵀ, conjugated multipliers. Mechanical. |
| LinMom_q | Ω·ik·du + ν(im/r·dz, −dz′) ∓ product_sum(z·du_t + dz·u_t …) | product_sum is FFT-grid multiply then project. Adjoint = grid multiply by conj(base field) then the same projection. Mechanical, but the dealias sizes and the real/Hermitian packing need care. |
| Accum_q | einsum with W·conj(test) | einsum with W·test (the transpose of Fields up to weights). Live-column and enriched-per-k branches. |
| exact-lift branch (lift_fields, resize to band ML) | resize up/down | resize is a zero-pad/truncate, self-adjoint pair |
| zone (_zmask, zone pack, _ptail_lin pressure tail) | masks plus a tail term | masks are self-adjoint; _ptail_lin needs its own adjoint (about 25 lines) |
| Rows_BC (gal_bc hook: DtN symbol rows replacing trace rows, bordered k=0) | linear in (dc, dR) restricted to trace rows | small support. Build its matrix by probing the trace-row outputs against boundary-supported inputs, then transpose explicitly. |
| phase row, packing (pack / P_S / make_real) | linear | pack_adjoint already exists (gal_jac.pack_adjoint) |

Implementation route: re-express the bulk (Fields → LinMom → Accum, per chunk) in jax.numpy (about 100 lines, product_sum via jnp.fft at the same dealias sizes) and take vjp. Check the forward against gal_jac.jac_action to 1e-12. Handle the BC rows and the zone tail separately. Verify with ⟨Jv, w⟩ = ⟨v, Jᵀw⟩ on random pairs to 1e-10.

Then, still needed: a contracting linear 𝒜 within 8 GB. Candidate: a frozen GMRES polynomial p(PJ)·P of degree ~40, with Pᵀ by transposed LU solves. P's Woodbury/LU factors support a trans solve.

Estimate: the Jᵀ build is a day-scale engineering task with dot-product tests at each stage. After that, each GKL step on I − 𝒜J costs about 2×40 matvecs ≈ 4 min. The full budget (Y, Z₁ certified by the 827-style KW bound, Z₂ from the exact bilinear form) is then hours of compute, not weeks.
