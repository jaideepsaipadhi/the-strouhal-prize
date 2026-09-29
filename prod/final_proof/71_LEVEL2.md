# 71 — Level 2 for the angular tail (BLOCKER A6 / D1-b)

Answers REFEREE_LOG "referee of 58, 59, 61" **C61-1** and ledger v16 blocker 6. 02_LEAF_LEDGER.md is not edited; the proposed ledger line is in §6.

Scripts (in `scripts/`):
- `a6_level2.py` → `a6_level2.log`. Sizing. The constants are evaluated in arb (python-flint, 256 bit), and the radial Λ_r,e come from 61's exact `lam_q`. Runtime < 5 s.
- `a6_galerkin.py` → `a6_galerkin.log`. FLOAT sanity check, not part of the proof. It solves 1-D per-m generalized eigenproblems with C² quintic Hermite elements on the 61 layout. Runtime 116 s.

## 0. Status

| # | Statement | Status |
|---|---|---|
| T1 | **Theorem 71-L2** (weighted global level 2, angular tail): Σ_e G_e‖∇u‖²_e ≤ c_M·max_e(G_e b_e²)/(M+1)² · ‖Δu‖², with c_M = M/(M−2), for every G_e ≥ 0 | **PROVED** (§1) |
| T2 | The same bound with G_e replaced by G_full,e²b_e²/M² controls the stretching term: Σ_e G_full,e‖u‖_e‖Δu‖_e ≤ √c_M·max_e(G_full,e b_e²)/(M(M+1))·‖Δu‖² | **PROVED** (§2) |
| T3 | So 47 §2.1 / 54 §2.2 element-local q₂ is RESTORED for T_B. The angular Λ is Λ_θ,e = (M+1)/(b_e√c_M) (G_sym term) and √(M(M+1)/√c_M)/b_e (G_full term). The cost relative to 47/54's M/b_e is ≤ 0.17% at M ≥ 263 | **PROVED** (§3) |
| T4 | Near-sharpness. The Galerkin lower bound on the sharp per-m constant is 0.94–0.95× the T1 bound at m = 604, for G_sym and for single-element weights (including the P5 counterexample weight on an interior element) | COMPUTED (float) |
| T5 | Sizing at the 54 headline targets: **M = 603 (Np = 1207)**, unchanged from 54. Radial p_e = 48 / 24 / 32 on the wall and inner elements, and 32 on the far elements. On the h = 4 elements in [4, 28] the target is 17.64 and the certified Λ_r(64) is 16.47, so it is not met there | **Q = 0.2157 at certified p** (target 0.188). The residual is radial (61 / C61-2), NOT A6 |
| T6 | Ring-variable M_e (per element) | **CONDITIONAL**: needs per-mode tail clamping at the ends of the free runs (§4) |

**Headline.** Option (a) closes A6 with a closed-form constant. Options (b) and (c) are not needed.

The referee's global fallback needed Λ ≈ 49, i.e. M ≈ 4900 and p ≈ 190. T1 instead gives **M = 603** and **p ≤ 48** except on the three h = 4 elements in [4, 28]. There p ≈ 69 is needed, which requires P1 certification beyond p = 64, or else splitting those elements to h = 2 and taking p ≈ 35, i.e. tabulated p = 48 after a P1 rerun for the new ρ.

## 1. Theorem 71-L2 (proof)

**Setting.**
- The elements are e = [a_e, b_e] with piecewise-constant weights G_e ≥ 0.
- ψ ∈ H³(D), D = {1 < r < 100}, with ψ = ∂_rψ = 0 at r = 1 and r = 100, so ∇ψ = 0 on ∂D.
- Every Fourier mode of ψ has |m| ≥ M+1, with M ≥ 3.
- u = ∇^⊥ψ, so |∇u| = |D²ψ| and |Δu| = |∇φ| with φ = Δψ.
- ψ″ = 0 at r = 100 (C1(b)) is **not** used.

**Step 1 (smooth majorant).** Put g(r) := max_e G_e·exp(−2·dist(log r, [log a_e, log b_e])). Then:
- g ≥ G_e on e.
- g is Lipschitz, and |r g′(r)| ≤ 2g a.e., because each term has |d log/d log r| ≤ 2.
- sup_r g(r)r² = max_e G_e b_e². For r > b_e, the term is G_e b_e² (r/b_e)^0 ≤ G_e b_e². For r < a_e, it is G_e r⁴/a_e² ≤ G_e a_e². This is exactly where the exponent 2 is needed.

**Step 2 (commutator identity).** Let X := ∫g|D²ψ|². Integrate by parts once in ∫gψ_ijψ_ij and once in ∫gψ_iiψ_jj. The boundary terms carry ψ_i = 0, and the ψ_iψ_ijj terms cancel. This leaves

  ∫g(|D²ψ|² − |Δψ|²) = ∫∇ψ·(Δψ·∇g − D²ψ∇g) = ∫∇ψ·adj(D²ψ)∇g.

The 2×2 cofactor matrix adj(H) = (tr H)I − H has the same operator norm as H, so the norm is ≤ |H|_F. Hence

  |E| ≤ ∫|g′||∇ψ||D²ψ| ≤ (∫(g′²/g)|∇ψ|²)^{½} X^{½}.

**Step 3 (angular Poincaré on ∇ψ).** The Cartesian components ∂_iψ have modes |m′| ≥ M (61 P3). So on each circle, ∫|f|²dθ ≤ (r/M)²∫|∇f|²dθ for any radial weight. With w = g′²/g this gives ∫w|∇ψ|² ≤ ∫g(rg′/(gM))²|D²ψ|² ≤ (2/M)²X. Hence |E| ≤ (2/M)X.

**Step 4 (Poincaré on φ, angular only, no BC).** φ has modes |m| ≥ M+1, so

  ∫gφ² ≤ sup(gr²)/(M+1)² · ∫|∂_θφ|²/r² ≤ max_e(G_e b_e²)/(M+1)² · ‖∇φ‖².

**Conclusion.** X ≤ ∫gφ² + (2/M)X. Hence

  Σ_e G_e‖∇u‖²_e ≤ X ≤ (M/(M−2))·max_e(G_e b_e²)/(M+1)² · ‖Δu‖².  ∎

**Why P5 is not contradicted.** The counterexample χr^m e^{imθ} has Δu = 0 on e, but its ‖Δu‖ is paid in the transition region. The bound is global on the right-hand side. It is element-weighted only on the left-hand side, which is all that q₂ needs.

## 2. G_full term and the mixed tail

**G_full term.** Cauchy–Schwarz gives Σ_e G_f,e‖u‖_e‖Δu‖_e ≤ (Σ_e G_f,e²‖u‖²_e)^{½}‖Δu‖.
- Angular part. Local level 1 (61 P3) gives ‖u_A‖_e ≤ (b_e/M)‖∇u_A‖_e. Then T1 with weights G_f,e²b_e²/M² gives √(c_M)·max_e G_f,e b_e²/(M(M+1)).
- Radial part. The bubbles use 61 P2 element-locally: ‖u_B‖_e ≤ ‖Δu_B‖_e/Λ_r,e².

**Mixed tail u = u_B + u_A.** The ψ-modes are disjoint, so all four forms ‖∇u‖²_e, ‖u‖²_e, ‖Δu‖²_e and ‖Δu‖² split with no cross terms (61 P4, as refereed). Therefore

  Q ≤ (a_s + √a_f)/ν,
  a_s = max_e max(G_s,e/Λ_r,e², c_M G_s,e b_e²/(M+1)²),
  √a_f = max_e max(G_f,e/Λ_r,e², √c_M G_f,e b_e²/(M(M+1))).

This is a max-of-maxes rather than 54's max_e of sums. The two coincide when the same element binds both terms, as at G_full = 2G_sym.

**54 q_π (wall).** The ‖∇u‖ on the wall element is T1 with weight 1_wall. The effective Λ_w is 402 at M = 603, which is ≥ 175.3.

## 3. Constants

| M | 263 | 603 |
|---|---|---|
| c_M = M/(M−2) | 1.00766 | 1.003328 (arb) |
| Λ_θ,e·b_e (G_sym term) | 263.0 | 603.0 |

For comparison, 47/54 used M/b_e, and the P3 local L1 constant is also M/b_e. The loss is a factor √c_M ≤ 1.0038, which is absorbed by the +1 in (M+1).

## 4. Ring-variable M_e (T6)

The proof works per mode m on each maximal run of elements where m > M_e. Only two things are needed:
- ψ_m = ψ_m′ = 0 at the run ends, so that the step-2 boundary terms vanish;
- η = 2/(m−1) ≤ 2/min M_e.

If the core's mode-m functions on the resolved elements are clamped (ψ, ψ′, ψ″ = 0 at the run ends), T1 holds with the same constants. If they are not, the boundary term ∮g∇ψ·(D²ψ−ΔψI)n is OPEN. **Recommendation:** use a global M. It costs nothing here, because the far element already sets M = 603 = Np_max in the 54 headline.

## 5. Self-referee

- **R1. Boundary terms.** Both IBPs carry the factor ψ_i, which vanishes because ψ = ψ_r = 0 at r = 1 and r = 100 (ψ_θ = 0 follows from ψ = 0). H³ gives ψ_ijj ∈ L². g ∈ W^{1,∞}, so the product rule holds. ✓
- **R2. The sign/structure of E.** E = −∫∂_jg ψ_iψ_ij + ∫∂_ig ψ_iψ_jj, i.e. ∇ψ·(Δψ I − D²ψ)∇g. For 2×2 symmetric H, ΔψI − H = adj H, and ‖adj H‖_op = ‖H‖_op. ✓
- **R3. The mode shift.** η uses M (the modes of ∂_iψ are ≥ M), not M+1. Step 4 uses M+1 (φ is a scalar with ψ's modes). 54's vector remark ((|m|−1)/r) is consistent with this.
- **R4. The exponent 2 is sharp for sup gr² = max G_e b_e².** A smaller exponent would let the leakage exceed G_e b_e² outward. A larger one raises η. Any κ₀ ≥ 2 is allowed and gives c = M/(M−κ₀).
- **R5. Float check.** Galerkin sup ≤ the bound in all 20 cases. The ratio rises to 0.94–0.95 at m = 604, so T1 is near-sharp and nothing is lost. The mesh is converged to 2e-9. This check is a lower bound only, not a proof.
- **R6. Not closed here.**
  - The radial Λ_r on the h = 4 elements for r < 28 (p > 64; 61's table) is a C61-2 item.
  - G_sym and G_full are ASSUMED (D1-a).
  - The −Δ vs −PΔ pairing (blocker 7) is untouched. T1 bounds ‖Δu‖, and 54 converts that to ‖PΔu‖ via γ.
  - The Schur rule's larger Λ_θ (54 C6, 62) is a separate sizing, and T1 is compatible with it.

## 6. Proposed ledger line (02 not edited)

> 71 Level 2: A6 CLOSED (PROVED). Weighted global L2 for the angular tail: Σ G_e‖∇u‖²_e ≤ (M/(M−2))max_e G_e b_e²/(M+1)²·‖Δu‖², via a log-Lipschitz majorant and a cofactor commutator. Element-local q₂ is restored with Λ_θ,e = (M+1)/(b_e√c_M). Sizing: M = 603 (as in 54), not ~4900. Residual: radial p > 64 on the [4, 28] h = 4 elements (Q = 0.216 at p = 64 vs 0.188): extend P1 or split the elements.
