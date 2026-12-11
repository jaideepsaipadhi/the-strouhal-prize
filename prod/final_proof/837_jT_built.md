# 837 — Jᵀ for the gal space-time system: built and verified (production: dot test 5e-14, 4.5–6 s per application)

scripts/gal/jt.py, `jacT(x, w, size)`: the packed transpose with ⟨J v, w⟩ = ⟨v, Jᵀ w⟩ (real), for the zone layout.

Structure (836 spec), each piece a hand adjoint reusing gal primitives:
- **Bulk** (Fields → LinMom → Accum per quadrature chunk), `bulkT`.
  - Accumᵀ = test projection with conjugated tests.
  - LinMomᵀ uses the fact that multiplication by a *real* background field is self-adjoint up to band truncation, so each product_sum term transposes to a product_sum with the same real field, then a resize back. The Ω·ik parts conjugate.
  - _deriveᵀ is explicit, and Fieldsᵀ = eval matrices conjugated.
  - Covers both the exact-lift (band ML) and plain branches.
- **BC rows**, `rowsT_an`: analytic, from gal_bc.Closure.dense_blocks(k, Ω). The rows are complex-linear in the four trace derivatives at R (Aᵈ, Bᵈ matrices), except the k = 0 drag term D = Re F_x, which depends on the wall ψ_rrr at m = ±1. That D term is the piece a first probe missed. The m = 0 ψ-trace row is left unwritten (flux dof), so the transpose mask is (k, m≠0, ti₀) ∪ (k, all m, ti₁).
- **Zone mask** (self-adjoint) and **packing**: Packᵀ(w) = unpack(w / mult) with multiplicities 2 and 4; Unpackᵀ = gal_jac.pack_adjoint.
- **Phase row** gradient i·ref[K+1]. **Ω column** via one forward jac_action(e_Ω).

Verification:
- **Tiny size** (3,6,12,2,G8:2:24:3,Z8.0:6, N = 4385): against the dense J built column by column, ‖Jᵀw − J_denseᵀ w‖/‖·‖ = 5–6e-16.
- **Probe-based vs analytic rows transpose**: agree to 2.5e-16.
- **Production** (6,10,176,10,G8:2:24:3,Z8.0:96, n = 573,643, orbit x̄): ⟨w, Jv⟩ vs ⟨Jᵀw, v⟩ on random pairs, relative 5.4e-14 and 2.8e-15. Jv takes 2.4–2.7 s, Jᵀw 4.5–6.2 s.

This removes blocker (a) of 831. Next: (b) a contracting linear 𝒜 that fits in 8 GB, with its transpose. The bm=0 Oseen PC's LU supports transposed solves. Then GKL on I − 𝒜J and on 𝒜, in a weighted norm.
