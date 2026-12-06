# 784 — The phase mode is strongly non-normal: left/right cosine ≈ 1e-3, so the bordered system's phase direction costs ~1e3

Data: E's right Floquet vectors (744) and left vectors (744, Eᵀ Arnoldi), matched by eigenvalue. The phase mode is
the real 0.9574 (766). Restricted to the disc block Y, a left/right eigenvector pair of E gives the left/right
null-direction pair of the Schur complement I − Ψ' (exactly at μ = 1, approximately at 0.957).

| mode | cos(w, v), full packed state | Y only, Euclidean coefficients | Y only, enstrophy + 0.1·energy |
|---|---|---|---|
| 0.9574 (phase) | 5.4e-5 | 1.3e-3 | **7.4e-4** |
| 0.9937, 0.9817 (spurious Im m=0, as control) | 0.64, 0.49 | 0.64, 0.49 | 1.00 |

Block structure of the phase pair (full state): the right vector sits in the records (GK readout 0.94, z0 0.28,
Qtab 0.18, Y 0.018). The left vector sits almost entirely in Y (1.00; z0 6e-3, others ≤ 1e-2). Within Y the two are
nearly orthogonal in the physical norm.

Consequence for the NK, Schur level (Y, Ω), bordered with the phase condition ⟨ℓ, Y⟩ = 0 and the Ω-column
c_Ω = −(2π/Ω²) ẏ(T):
- Unbordered, the phase direction of I − Ψ' has σ ≈ |1 − μ| · cos ≈ 0.043 × 7.4e-4 ≈ 3e-5, i.e. ‖(I − Ψ')⁻¹‖ ≳ 3e4.
  Unusable without bordering.
- Bordered, the phase direction's pivot is ≈ |w·c_Ω| / (‖w‖ ‖c_Ω‖) ≈ cos(w, ẏ) ≈ 1e-3, since v ≈ ẏ. So the
  bordered inverse carries a factor ~1e3 in that one direction. In NK terms b gains up to ~1e3 there. Against
  Y ≈ 5.5e-5 that gives Y·b ≈ 0.06 in the phase direction alone. Not fatal by itself, but it uses most of the
  margin, and the quadratic term 2Y b Z₂ then needs Z₂ ≲ 1/(2·0.06) ≈ 8 in the same norm.
- The choice of phase condition matters: ℓ = w (the left null vector) is optimal and makes the bordered pivot
  |w·c_Ω|/‖w‖‖c_Ω‖ independent of the right vector. ℓ = ẏ(0) (the usual Poincaré condition) gives the same order
  here, because c_Ω ∝ ẏ.

Why so non-normal. The phase mode's right vector is the time derivative of the whole exterior (records), while its
left vector, the sensitivity of the period to perturbations, is concentrated near the body. This is the standard
picture for wakes (adjoint modes localise upstream/near body, direct modes downstream: Giannetti–Luchini
wavemaker), here amplified by the exterior record blocks.

Caveats: these are E's vectors at μ = 0.957, not Ψ''s exact null pair, and the norm is the provisional
enstrophy + 0.1·energy one. A clean number needs the Schur-level pair at μ = 1, by inverse iteration on (I − Ψ')
and its adjoint (psi_fwd/psi_adj exist; ≈ 17 min per application).

Next: estimate σ_min of the bordered Schur operator directly with a few inverse-iteration steps, using the
deflated-Neumann solver of 748–753 for the inner solves, and fold the result into the NK budget.
