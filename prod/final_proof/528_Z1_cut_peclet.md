# 528 — Z₁: the angular cut sits in the advection-dominated regime. Cell Péclet U r/(ν M) ≈ 7 at r = 48 rules out a coercive-tail Z₁ for gal's disc.

## Setup
For Z₁ = ‖I − A DF(x̄)‖, the standard route (Nakao/Plum type) is:
- band N = gal's modes (|m| ≤ M, |k| ≤ K, radial elements), tail T = the complement;
- A = (P_N DF P_N)⁻¹ ⊕ (coercive tail inverse).

DF is invertible with controlled norm if the tail Schur complement S = D_T − D_TN D_N⁻¹ D_NT stays coercive in V → V′.

## 1. The tail block alone is coercive. Proved here.
Energy identity: Re⟨DF v, v⟩ = ν‖∇v‖² + ⟨v·∇U, v⟩.
- Advection by the base flow is skew. U is divergence-free and v = 0 at the wall. The outflow flux is ≥ 0.
- Per angular mode, |v_m(r)| ≤ (r/m)|∇v_m(r)| pointwise in r. So on the tail
  |⟨v·∇U, v⟩| ≤ sup_r |∇U(r)| r²/M(r)² · ‖∇v‖².
- Values from the orbit: |∇U| ≈ 3 at r ≈ 1–3, 0.3 at r ≈ 8, 0.03 in the wake at r ≈ 48. With M = 96 for r < 8 and M = 176 beyond:
  - r = 3: 3·9/96² ≈ 3e-3;
  - r = 8: 0.3·64/96² ≈ 2e-3;
  - r = 48: 0.03·(48/176)² ≈ 2e-3.

  All are ≪ ν = 0.04. **D_T is coercive with ν′ ≈ 0.037.**

## 2. The cross-coupling is not small, and cannot be made small with feasible M
The free-stream part of D_NT is U∞∂_x. In polar modes it couples m to m ± 1, so it acts exactly across the cut.
- Bound: |⟨U∂_x v_N, w_T⟩| ≤ |U|‖∇v_N‖‖w_T‖ ≤ |U|(R/M)‖∇v_N‖‖∇w_T‖, and symmetrically for D_NT. So ‖D_NT‖, ‖D_TN‖ ≲ |U|R/M.
- Schur coercivity needs (|U|R/M)²·‖P_cut D_N⁻¹ P_cut‖ < ν′. The band inverse at the cut modes is local: at scale r/M, the response is damped by
  ν(M/r)² within a transit. So in V′→V it is ≈ c/ν with c = O(1). The condition becomes

  **Pe_m² = (U R/(ν M))² ≲ ν′/(c·ν) ≈ 1, i.e. the cell Péclet number of the angular cut must be ≲ 1.**

- Values: Pe_m = U r/(ν M(r)).

  | | r = 8 (M = 96) | r = 48 (M = 176) |
  |---|---|---|
  | Pe_m | 2.1 | **6.8** |
  | M needed for Pe_m ≤ 1 | — | ≥ U R/ν = **1200** |

  With the global b ≈ 300 in place of the local c/ν it is worse still: M ≈ 4000.
- **gkc on workarounds:**
  - A larger M: killed, ×7–25 beyond feasible.
  - A weighted norm: killed. The skew coupling is invariant under radial weights, and angular weights trade into L, as in 524.
  - Tail inverse including U∞∂_x: alive, see §3.

## 3. Consequence: what the decomposition must be
The obstruction is purely the free stream advected across a polar cut. In a Cartesian (or Oseen-diagonal) representation U∞∂_x is **diagonal**: it
couples nothing. In flow-aligned parabolic coordinates (W) it couples only along streamlines. So:
- **The polar Galerkin disc must satisfy Pe_m(r) ≤ 1 throughout**, i.e. R_polar ≲ ν M/U: about 4 at M = 96, 7 at M = 176, 15 at M ≈ 375.
  This matches the Dirichlet-zone radius r < 15 of the 457 A1 architecture, which used the polar modes only in the projector near the body.
- **Beyond R_polar, the band/tail split has to be made in an Oseen-diagonal representation.** Its tail inverse is the Oseen resolvent
  (∂_t + U∞∂_x − νΔ)⁻¹, explicit by Fourier transform in a free-stream frame. The only cross-coupling left is (U − U∞)·∇ + v·∇Ω̄. That is
  - small upstream and laterally, where the deficit is < 1e-3 (521);
  - O(0.1) in the wake, where W's parabolic coordinates resolve it along streamlines.
- gal at R = 48 remains the right **approximate solution** x̄ (Y₀ ≈ 3.6e-5, 527). The obstruction is in the **certificate operator A**, not in x̄.

## 4. Status of the NK budget
| quantity | value | status |
|---|---|---|
| Y₀ (H¹) | ≈ 3.6e-5 | measured proxy (527) |
| b | ≈ 300 | Krylov + Stuart–Landau (523/524) |
| L | 4 | proved (510) |
| Z₁ | **not available for the polar split at R = 48**, because the cut cell Péclet number is 7 | 528 |

## Next
Design the A for the exterior split: polar inner disc r ≤ R_p with Pe_m ≤ 1, plus an Oseen-diagonal exterior. Then derive Z₁ as
‖A_ext((U − U∞)·∇ + ·∇Ω̄)‖ plus the inner/exterior interface term. The first number to get is that wake-deficit term: ‖(U − U∞)‖ in the
weighted Oseen norm along the wake.
