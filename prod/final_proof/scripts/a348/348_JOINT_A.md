# 348: the joint (A × S) block with Theorem A's operator in the k = 0 slot. Once A's own inverse norm is used, the joint route FAILS (IND). Z₁_eff = 0.180 at the smallest defensible transfer, against a budget of 0.1327. Break-even τ* ≈ 1.62.

Scripts are in `a348/`. Everything is numpy float, so every number here is **IND**.
- `joint348.py`: reuses `a346/joint346.build` verbatim, with two models of the A block.
  - **M1**: L_A⁻¹ = τ × (one-mode inverse), a scalar transfer to Theorem A's units.
  - **M2**: an n_η = 6 Hermite chain with μ_n = g + n/2 and an internal c-pairing of Neumann gain 0.888, placed on the source direction (the worst case).
  - It measures κ, ℓ_0S, ℓ_S0, the loop eigenvalue, min|eig Σ|, the relative ‖(K⁻¹)_AS‖, and the direct-Y ratio y_dir.
- `assemble348.py`: assemble346 rerun with the measured κ(τ), and with Y_A taken from the joint inverse.
- Run (from `scripts/`):
  `KUSE=3 NC=160 CN=0.544 TRACE_JSON=$PWD/a343/trace343_r280.json TAUS="1,...,62.9" TAU0S="1,2.89" python3 a348/joint348.py a343/sol329_K3_N64_H0.25_Q0_eta_r280.npz` (20 s), then `python3 a348/assemble348.py`.
- Outputs: `joint348_K3_n160.{json,log}`, `assemble348.log`.
- No file outside a348 was edited.

## 1. What the 346 joint block actually used for L_A
The k = 0 diagonal in street312/329/346 is the one-mode model x y₀′ + μ₀y₀ with μ₀ = 1, so ‖K_AA⁻¹‖ = **1.000** (json G_AA). The couplings are normalised in 305's Theorem-A units:
- O16: Lip_0S, a D_w source norm on k = 0 data, with kap0 calibrated to 305;
- O17: s_w = 0.10 per unit of h₀ in Theorem A's norm.

Between the two, the response map D_w-data → h₀ is therefore taken as **1**. In Theorem A that map is A's readout chain, from the certified rows of chain345 (r300, cert rows, RES band, RF 0.01):

| A-inverse class (data → readout used by O17) | factor τ |
|---|---|
| one-mode (346) | 1 |
| n₀ per unit N₃ data (TH 1), level 2 before the loop | **2.89** |
| b0_A per unit N₃ data | 11.06 |
| n₀ per unit L²_w data (TH θ_S 6.11) | 17.67 |
| n₀/(1 − loop 0.888), the full A inverse on N₃ data | 25.8 |
| b0_A per unit L²_w data | 62.9 |

The loop invariance only partly helps:
- κ and the loop product are unchanged when the A-norm is rescaled by a scalar, but only if B and C refer to the **same** A-state unit.
- Here B is in D_w-data units and C is per unit A-state, so A's inverse norm (τ) enters once. This is the factor that 305's "the A-block's own inverse norm multiplies it once more" refers to.
- v82's T4 and 346 both left it at 1.

## 2. Theorem A′ (joint, statement)
**Setting.**
- X_J = X_A × X_S, with ‖h‖_J = max(‖h_A‖_A/w_A, ‖h_S‖_S/w_S) and t = w_S/w_A.
- X_A is Theorem A's state space (unified-τ/N₃ level-3 norm, Λ̄_w ≤ 3.535 arb, route B, loop ℓ_A = 0.888).
- 𝕃_J = [[L_A, −B], [−C, L_S]], where L_A is **Theorem A's operator verbatim**, with ‖L_A⁻¹‖_{D→A} ≤ b_A.

**Hypotheses.**
- (A′0) τ_A := sup_h ‖L_A⁻¹Bh‖_A / ‖Bh‖_{D_w} ≤ b_A. This is the A-inverse restricted to the O16 source class, read in O17's input norm.
- (A′1) Σ = L_S − C L_A⁻¹ B is invertible. The S row satisfies E_SA/t + ‖E_Σ‖ ≤ s < 1.
- (A′2) Z₁_A^J = z_A + E_AA + t‖L_A⁻¹BE_Σ‖ < 1.
- (A′3) b_J = b(1 + κ_t), where κ_t = ‖L_A⁻¹BΣ⁻¹CL_A⁻¹‖/b + t‖L_A⁻¹BΣ⁻¹‖/b. These are evaluated with L_A⁻¹ at its τ_A, not with the one-mode inverse.
- (A′4) Y_A^J := ‖(𝒜_J F)_A‖ ≤ y·b·Y_A. The residual enters **once**, with y measured directly (no (1+κ) inflation).
- (A′5) (1 − Z₁_A^J)²(1 − η) ≥ thr·K_tr·(1 + κ_t)·y.

**Conclusion.** Then the joint (A, S) problem has a unique zero in the radii ball (Theorem J of ASSEMBLY_JOINT, with 𝒜_A equal to Theorem A's inverse). ∎ (structure PROVED; all values IND)

## 3. Measured (K_c 3, n_c 160, c_N 0.544, r280 trace, amplitudes propagated ×0.94; Σ-defect K₁ n480)
| τ | ℓ_0S | loop eig | min\|eig Σ\| | κ | κ_t | y_dir | **Z₁_eff** (b once, Y direct) | p2 |
|---|---|---|---|---|---|---|---|---|
| 1 (346) | 0.172 | 2.8e-3 | 0.932 | 0.072 | 0.094 | 1.00 | 0.108 PASS | 0.147 |
| 1.5 | 0.258 | 4.3e-3 | 0.932 | 0.109 | 0.143 | 1.00 | 0.128 PASS | 0.184 |
| **≈1.62** | — | — | — | — | — | 1.00 | **= 0.1327 (break-even τ*)** | — |
| **2.89 (n₀, N₃)** | 0.497 | 8.2e-3 | 0.932 | 0.219 | 0.287 | 1.00 | **0.180 FAIL** | 0.277 |
| 11.06 | 1.90 | 3.1e-2 | 0.932 | 1.06 | 1.42 | 1.73 | 0.550 FAIL | 0.620 |
| 25.8 (n₀/(1−loop)) | 4.44 | 7.3e-2 | 0.932 | 3.83 | 5.31 | 4.54 | 0.832 FAIL | 0.857 |
| 62.9 | 10.8 | 0.18 | 0.850 | 27.1 | 40.8 | 29.1 | 0.976 FAIL | 0.980 |

Readings:
- **Σ stays invertible** for τ up to 62.9 (min|eig| ≥ 0.85, loop eigenvalue ≤ 0.18). The structural claim of 346 survives: no small gain is needed.
- **κ is not small.** It is ≈ 0.076·τ (with ×0.94² propagation), superlinear for τ > 5. b_J = b(1 + κ_t) eats the budget.
- **(iii) Y_A with the joint inverse.**
  - For smooth decaying k = 0 residual profiles (x^{−½}, e^{−s/2}, x^{−1}, trace-shaped), y_dir = **1.000** for τ ≤ 2.89. So b enters once, and p = 1 is justified there.
  - For a constant profile, y = 1.08–1.25.
  - For τ ≥ 5, y grows like κ (p → 2).
- **(ii) Hermite chain (M2).**
  - The 6-mode chain with internal Neumann 0.888 on the source direction has block inverse 4.18. That is less than 8.93, because the off-source modes do not see the loop.
  - At equal per-mode unit, κ is 0.085 (τ₀ 1) and 0.261 (τ₀ 2.89). This is ≈ M1 within 5 %, so the chain structure does not change κ beyond the scalar calibration.
  - The one-mode "defect ~1" warning of 346 §1 is a statement about the *numerical* Schur complement. Here the block is exact, so it does not arise.
  - **But M2's source and readout profiles are equidistributed placeholders. The Hermite projections of the street Reynolds stress and of O17's readout were NOT computed.**

## 4. Honest status
- **PROVED (structure):** Theorem A′, with b entering once when Y is computed directly.
- **IND:**
  - break-even τ* ≈ 1.62;
  - Z₁_eff = 0.180 at τ = 2.89 (the smallest defensible Theorem-A transfer: level-2 n₀ on N₃ data, before the loop).
  - With the loop's Neumann factor (τ 25.8): 0.83.
- **Verdict: with Theorem A's certified readouts in the k = 0 slot, the joint route FAILS against 0.1327 (IND).** The 346 PASS (0.108) relied on the one-mode inverse norm 1.
- **What could reverse it:**
  1. A genuine Hermite-chain computation of τ_A on the actual O16 source shape. This needs ‖L_A⁻¹Bh‖_A/‖Bh‖_D ≤ 1.6, i.e. below n₀ by ×1.8. That is plausible only if the street Reynolds source is nearly orthogonal to the slow modes. Not computed.
  2. Re-deriving s_w (O17) per unit of the **readout actually consumed** (n₀-pointwise). If s_w = 0.10 was already per unit of the full A-state norm, then the pointwise readout share n₀/b0_A ≈ 0.26 lowers the effective τ to ≈ 0.75 for τ = 2.89, which gives a PASS. This normalisation of s_w is **unresolved** and is now the decisive question.
  3. A different budget (Z₂^A, K_tr).
- **Not done:** the interface inversion, K_c 3 at n_c ≥ 400, c_N in arb (all carried over from 346).
