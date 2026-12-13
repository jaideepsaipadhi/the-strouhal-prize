# 869 — Transposes for the reduced-basis 𝒜 pieces, verified; exact transfer matrices

- **full / red are exact adjoints:** ⟨full y, x⟩ = ⟨y, red x⟩ to all digits (3.705364079049e+02 both ways). So J_red = red∘J∘full has transpose red∘Jᵀ∘full, with gal's jt.jacT (837).
- **Coarse ↔ fine transfer as an explicit matrix** (lean.py). R.red∘R2.full is block-diagonal per radial dof, E_j = Q_jᵀ Q2_j, plus the Ω coordinate. Checks: E matches 2.4e-15, Eᵀ matches R2.red∘R.full 2.4e-15. Storing E (restricted to the coarse k ≤ 3 columns) replaces the whole second Reduced object, which is the 6.2 GB memory fix for 867/868.
- **redT.py:**
  - pcT(R, ·), the adjoint of the reduced exact-mean PC. The chain is Q, packᵀ = unpack(·/μ), P_S∘make_real, conj-fill adjoint, per-k M_k⁻ᴴ, Wm, and zone pack_adjoint.
  - M_k⁻ᴴ for the exact-Schur split block: A11⁻ᴴ by splu trans='H'. The bordered band LU's Hermitian solve uses zgbtrs trans = 2 and lu_solve trans = 2.
  - JredT(R, x, w).

Dot tests (dotT.py, production size, PC loaded from disk):

| operator | ⟨v, Op u⟩ | ⟨Opᵀ v, u⟩ | relative difference |
|---|---|---|---|
| reduced PC | 2.4132171283e+02 | 2.4132171284e+02 | 3.2e-11 |
| reduced J | 4.0296938582e+11 | 4.0296938582e+11 | 4.1e-15 |

The 3e-11 for the PC is the f32 coupling blocks (RED_C64_COUPLING) entering both directions with different rounding.

Remaining transposes are compositions of these: coarse solve via splu trans='T' with E/Eᵀ, and the deflations Q = U(UᵀJU)⁻¹Uᵀ.
