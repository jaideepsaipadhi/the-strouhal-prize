# 187 — I2 design fix: weighted k = 0 data norm (154-I1 hybrid) + group-A far-wake inverse

## 0. Decision (user-approved v35)
154-I1 ("forces all-Hilbert", downgraded to DECISION in v29) is decided in favour of the **hybrid k = 0 norm**:
- k ≠ 0: unchanged (L² mod gradients data / 154 norms; 182–186).
- **k = 0: weighted data norm** ‖f‖_{Y^{(0)}} := ‖r^α ψ_f‖_{L²(r ≥ 1)} (weighted H⁻¹; ψ_f = stream function of Pf, ψ_f(1) = 0), α = 1 on
  r ≤ R₀; for r ≥ R₀ the data norm is group A's similarity-weighted sup norm (A_ROUND4/re65 chain; data weight min(W⁴, Ŵ⁵V²)).
- **k = 0 exterior inverse X̂₀ := interior weighted solve on [ρ₀, R₀] ⊕ group-A far-wake OU inverse on r ≥ R₀**, R₀ = 200
  (Re = 65 constants, D = 1.55: Γ 1.86, Γ_g 4.68, Γ₁ 3.39, b0_A 29.2; the chain FAILS at R₀ = 100/150, so R₀ ≥ 200 is forced).

## 1. Why: the unweighted classes diverge, the weighted class saturates (IND, N384 grid-converged, box R_D = 100)
x(k = 0) (exterior→core ring block, stream partition), data truncated at XRMAX:
| data class | XRMAX 45 | 75 | 100 | growth per unit log r (45→75, 75→100) |
|---|---|---|---|---|
| L² (α = —) | 15.5 | 31.1 | 35.3 | ×2.3 total |
| H⁻¹, α = 0 | 3.62 | 5.93 | 7.04 | +4.5, +3.8 (not decaying: Stokes-paradox log) |
| H⁻¹, α = ½ | 0.575 | 0.827 | 0.918 | +0.49, +0.31 |
| **H⁻¹, α = 1** | 0.092 | 0.119 | **0.127** | **+0.053, +0.025 (geometric, limit ≈ 0.133)** |
(Absolute values are not comparable across α — the norms differ; the diagnostic is the growth rate.) With α = 1 the far data's influence on
the ring decays like a convergent series; α = 0 is consistent with the whole-plane log divergence (186 referee). Box caveat: R_D = 100
Dirichlet box; the saturation is inside the box, and r > R₀ is handed to group A anyway, so the box is only used where it is valid
(r ≤ R₀ needs an open edge at R₀ = 200 — the group-A inverse supplies it).

## 2. Is the physical k = 0 data in this class? (the reverse coupling of 154-I1)
k = 0 data in F(x̄) and DF are Reynolds stresses ∇·(v_j ⊗ v_{−j}) and the mean-flow coupling ∇·(ũ⊗v + v⊗ũ):
- ψ_f for f = ∇·G is ~ ∫G (one integration); ‖r ψ_f‖ requires G to decay faster than r^{-2} off-wake and to be integrable along the wake
  with the r weight. Vortex-street harmonics decay like e^{−κ_j x} (κ₁ = 0.0059) inside the wake and exponentially off it, so the class
  contains them — with a large constant ~ ∫ x e^{−2κ₁x}·(width √x) dx over the near/intermediate wake, i.e. the r-weight costs ≈ 1/(2κ₁) ≈ 85
  in the radial moment. This is the price of the fix; it lands in Y₀ and Z₂ at k = 0.
- For r ≥ R₀ the data are measured in group A's weights, where the Reynolds-stress term is part of the OU structure (Lemma A exterior
  coupling ≤ K_ext·A₁², 133/ROUTE_B_MATH).

## 3. Lemma list to close I2 under the hybrid design
| lemma | content | status |
|---|---|---|
| H1 | weighted k = 0 inverse on the annulus [ρ₀, R₀] with group-A DtN-type edge at R₀ (certified numerical solve, weighted norms in/out) | OPEN (compute: steady 2-D, one harmonic, cheap) |
| H2 | group-A far-wake inverse on r ≥ R₀ = 200 at Re = 65 | constants PROVED (Γ, Γ_g, Γ₁, b0_A); write-up + C_mr/IMS items OPEN (memory A-rounds) |
| H3 | embedding between the annulus weighted-H⁻¹ norm and group A's similarity sup norm at r = R₀ (matching, bordered 2×2 with the flux mode Q) | OPEN (structure known: A1 border, A3 flux formula) |
| H4 | Reynolds-stress map k≠0×k≠0 → k = 0 bounded into Y^{(0)} with the r¹ weight (Z₂ row) | OPEN (needs weighted v_k decay; 133 row 4 fails only for UNweighted L²) |
| H5 | k = 0 → k ≠ 0 coupling ũ⊗v_k with ũ in the weighted X^{(0)} (sup of ũ on the ring from weighted-H⁻¹ data: ring kernel bound) | OPEN |
| H6 | gluing E at k = 0 re-measured in the weighted norms (loop2 with α = 1 at k = 0) | OPEN (compute, cheap) |
| H7 | box-free confirmation: XRMAX sweep with an open edge (Oseen DtN at R_D) or R_D = 200 mean flow | OPEN (optional; H1 subsumes) |

## Status
I2 is **re-posed, not closed**: the design fix is adopted (154-I1 hybrid, k = 0 weighted data r¹ + group A beyond R₀ = 200), with IND
evidence that the weighted class removes the log divergence. Closing I2 = H1, H3, H4, H5, H6 (H2 constants already proved).

## Referee 187 (supersedes §1–§3 where they conflict)
- Code/adjoint ACCEPT; norm is ‖r^α ψ‖_{L²(area)} (fix the code comment). Output norm still unweighted: X^{(0)} untested.
- **§1 REJECTED as evidence:** unit-norm shell data at radius R have |ψ| ~ R^{−1−α}, so any α > 0 makes the log series summable trivially
  (α = ½ already decays). The saturation says nothing about α = 1. Withdraw "IND evidence that the weighted class removes the log divergence".
- **§2 REJECTED:** ∫x e^{−2κ₁x}√x dx ≈ Γ(5/2)/(2κ₁)^{5/2} ≈ 1e5 (≈1e4 cut at 200), not 85. Worse: k = 0 Reynolds stress carries net momentum
  flux (drag); its ψ need not decay like r^{−2}, so membership of the physical k = 0 data in the r¹ class is UNPROVED and likely FALSE
  without an explicit drag/flux mode. The e^{−κx} wake decay needs a citation.
- **§3 AMEND:** add (H8) the X^{(0)} output norm and C¹ of F in the hybrid space; (H9) the drag/flux mode at k = 0 as an explicit border
  (group-A A1 scalar / Oseenlet column) — H4 is expected to FAIL without it; (H10) justification of α; (H11) discretisation certificate for H1/H6.
- Status ACCEPT: I2 re-posed, not closed.
