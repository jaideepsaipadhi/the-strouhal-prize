# 870 — First GKL measurements of ‖I − 𝒜J‖: huge in the Euclidean coefficient norm; the culprits; and the norm is wrong

Everything is now in one process (z1est.py): the reduced J and Jᵀ (869), the reduced PC and its transpose, the coarse k ≤ 3 Galerkin solve with E/Eᵀ, and the deflations. Dot tests pass for the whole composite: ⟨v, Bu⟩ = ⟨Bᵀv, u⟩ to 9 digits. GKL top singular value, 3–7 steps (it converges fast), **Euclidean norm on reduced coordinates**:

| B | σ_max | note |
|---|---|---|
| I − 𝒜₃J (left; 𝒜₃ = 868) | 4.5e6 | |
| I − J𝒜₃ (right) | 8.0e5 | 2nd singular value 6.7e4 |
| I − J𝒜₂ (no outer deflation) | 6.3e5 | top vector: 96% k = 1, 70% at radial dof 65 (trace dofs 64–66) |
| same, coupling blocks in f64 (rebuilt PC, no c64) | 6.3e5 | f32 coupling **not** the cause |
| same, coarse columns at trace dofs removed | 3.9e5 | |
| same, **without the J₀ Ritz deflation Q** (Af = P) | **6.2e3** | top vector: k = 1, inner dofs 10–31 |

Findings:
1. **The 20-vector J₀ deflation (863) is harmful in operator norm.** Its Q = U(UᵀJU)⁻¹Uᵀ is built from J₀ Ritz vectors but used with the true J (cond(UᵀJU) = 2.3e4). It accounts for a factor of about 60. It helped GMRES (a Krylov method tolerates a few bad directions) but is wrong for a contraction bound. The same holds for the outer deflation (cond 3.8e8). **For Z₁, deflation must be designed for norm reduction, not eigenvalue placement.**
2. **What remains (6.2e3) is a measurement artefact of the norm.** The Euclidean norm on reduced coefficients weighs every coefficient equally, while J's rows span many decades (viscous m⁴/r⁴, closure DtN rows). The NK budget (510) is set in **X = ℓ¹_k(H¹)** with residuals in ℓ^∞_k(H⁻¹). Z₁ must be measured as ‖I − 𝒜J‖ in X, i.e. with the H¹ Gram matrix G (per k, per m, radial) in the domain:
  Z₁ ≈ ‖G^{1/2}(I − 𝒜J)G^{−1/2}‖ (ℓ² in k as a proxy, ℓ¹ for the bound).

## Next
- Build the reduced H¹ Gram matrix G_red = Qᵀ G Q (block-diagonal per k; per (k, m) radial Gram from the basis at the quadrature points: |u|² + |∇u|² for u = ∇^⊥ψ), with its Cholesky. Then re-run GKL on G^{1/2} B G^{−1/2}.
- Drop the J₀ deflation from 𝒜. Replace the outer deflation by a norm-aware correction (G-orthogonal Galerkin on the bad singular subspace) if the weighted Z₁ still has outliers.

Disk note: the PC was rebuilt in f64 couplings (pcsave64/band64, 4.9 GB). The c64 copy was deleted to make room. About 1.5 GB is free.
