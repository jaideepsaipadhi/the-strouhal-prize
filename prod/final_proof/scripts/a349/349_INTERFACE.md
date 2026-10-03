# 349 — The street/k = 0 interface at x = R₀ inside the core: coupling blocks, norms, Z₁ fit (2026-10-02)

Inputs: ASSEMBLY_JOINT (a346), 343, 322 (Lemma 322.1), 306 (Lemmas 306-1/306-2), 105.
Script: `iface349.py` → `iface349.log`. All numbers are numpy float, so they are **IND**. The norms are pipeline units, not Theorem A's similarity norm (the same caveat as 346 open item 1).

## 0. Verdict
- **The coupling blocks are derived (§1, PROVED as algebra).** There are three:
  - core→far trace map 𝒯 (finite rank per harmonic);
  - far→core street back-reaction ℬ_S (Biot–Savart, separable by Lemma 322.1, so 2n_ξ moments per harmonic);
  - far→core k = 0 back-reaction ℬ_0 (pressure/BS, through 306-1 as a transparency residual).
- **They do NOT fit in the 0.025 slack as perturbations.**
  - k ≠ 0, split: the S-row Perron root is 0.71 (amplitude propagated to R₀; 0.75 at r 280). The Perron weight t rises 0.105 → 0.45, and Z₁_eff goes 0.108 → 0.140. That costs **0.032 > 0.025: FAIL**.
  - The direct A-row term alone is small (0.003). The failure comes through t and κ_t.
  - k = 0: the back-reaction amplification is c_S₂·N_A = **1.38e4** (L²), or c_S₂·ν⁻¹ = **390** in the flux class. This has no perturbative chance.
- **They must be inverted jointly.** In both cases this costs only a finite border:
  - street: 2n_ξ moments per harmonic (Lemma 322.1);
  - k = 0: the force 2-vector F_h, the flux, and the trace of h_A at R₀.
  After that, the only Z₁ remnant is the numerical DtN/border defect Z₁^{DtN}. Its norm is **NOT measured**.
- **Status: REDUCED, not closed.** Z₁ = 0.108 stays valid *iff* Z₁^{DtN}·t·ℓ_0S ≲ 0.025, i.e. ‖𝒩′ − 𝒩′_num‖ ≲ 1.4 (pipeline units, at t 0.105 and ℓ_0S 0.165). That target looks generous, but it is unverified.

## 1. The blocks (unknown z = (x_c, h_A, h_S); x_c is the Galerkin core orbit on r ≤ R₀)
Operator: 𝕃 = [[L_c, ℬ_0, ℬ_S], [−𝒯_0, L_A, −B], [−𝒯_S, −C, L_S]]. B and C are O16 and O17 (346).

1. **𝒯 (core → far), the trace map.**
   - 𝒯 x_c = (γ_{R₀}u_0, (A_k(R₀))_{k≤K_c}, m_ξ(R₀)).
   - It is the restriction of the core orbit's Fourier–Hermite coefficients at x = R₀, plus the R₀ endpoint source moments.
   - Rank: n_η + K_c(1 + 2n_ξ).
   - Norm: ‖𝒯_S‖ ≤ ‖trace‖·Ĝ_core, and in rows ‖C_k‖ ∝ A₁. Measured proxy: the k = 1 memory **z_cf ≈ z_r𝒦·(0.1062/0.113) = 1.04**. The amplification is 1/γ₁ (Gdiag 266), seen through the e^{−γ₁Δx} propagation.
2. **ℬ_S (far street → core), Biot–Savart.**
   - By Lemma 322.1, (S_k y)(x ≤ R₀) = Σ_ξ w_ξ Q x·½e^{−(ξ−iθ)(R₀−x)}R_ξ(R₀). It is exact, separable and rank 2n_ξ.
   - Norm proxy: **z_fc ≈ Ĝ_core·‖X_𝒦r‖ = 2.86 × 0.056 × 0.94 = 0.151**.
3. **ℬ_0 (far k = 0 → core), pressure plus BS of h_A on r ≤ R₀.**
   - By 306-1: XYy = E_{e→c}X̂ρ_h. In the flux ⊕ FORCE class, 306-2 bounds it by ν⁻¹ = 32.5 (arb), and the bound is **linear in F_h** (a 2-vector) and G_h.
   - Norm: ≤ c_S₂·N_A (L²) = 1.38e4, or c_S₂/ν = 390 (flux).

## 2. Joint inversion (extends Theorem J)
- Eliminate x_c first. L_c has an exact Galerkin inverse with defect Z₁^c, and ‖L_c⁻¹‖ ≈ Ĝ_core 2.86 on k ≠ 0.
- The Schur complement on (h_A, h_S) is 𝕃_J − [𝒯_0; 𝒯_S]L_c⁻¹[ℬ_0, ℬ_S].
  - Its correction is **finite rank**, given by the borders of §1.
  - So invertibility is again a computed statement (a border matrix of size ≈ 2 + 1 + K_c(1 + 2n_ξ) ≈ 730 at n_ξ 120, K_c 3). No smallness is needed.
- With the 346 block-LU, the A-row picks up t·‖L_A⁻¹B‖·Z₁^{DtN}. The S-row picks up Z₁^{DtN} + Z₁^c·‖𝒯‖. The interface Perron entries z_𝒦r / z_r𝒦 disappear: r = ρ(E_Σ, q_r) (q_r 0.020).
- The k = 0 border (F_h, flux) is the same object as 105's E_Ω corrector / bordered_k0. That is consistent with the 105 architecture: E_ce/E_ec at k = 0 become **border rows**, not Z₀ entries.

## 3. Numbers (iface349.log)
| item | value |
|---|---|
| split S-row ρ (r 280 / R₀-propagated) | 0.75 / 0.71 |
| z_fc, z_cf, product (k ≠ 0) | 0.151, 1.04, 0.156 |
| perturbative A-row increment t·ℓ_0S·p/(1−p) | 0.003 (fits) |
| split via t, κ_t (346 table) | Z₁ 0.140: +0.032 > 0.025 **FAIL** |
| k = 0 back-reaction | 1.38e4 (L²) / 390 (flux) **FAIL** |
| joint: residual requirement | ‖𝒩′ − 𝒩′_num‖ ≲ 1.4 (A-row); ≤ 1 − s on the S-row |

## 4. Honest status
- **PROVED (algebra):**
  - the block form;
  - the separability of ℬ_S (322.1);
  - ℬ_0 is linear in (F_h, G_h) (306-1/306-2);
  - finite-rank Schur reduction.
- **IND:** every norm above. The z proxies reuse 343's X-interface kernels at R₀, but the kernel is the same exponential.
- **OPEN:**
  1. Implement the border rows in joint346 (moments at R₀, F_h, flux).
  2. Measure Z₁^{DtN} (ξ-quadrature plus border defect).
  3. N_A at production size, which only matters for the k = 0 border conditioning.
  4. The norm transfer to Theorem A units (346 item 1).
  5. Arb.
