# 23 — Range re-certification: Ω ∈ [0.42, 0.52], D ∈ [1.35, 1.55] (2026-09-27)

Trigger: FreeFEM run D gives Ω = 0.436271 (St 0.13887) and C_d = D = 1.39546. Both lie outside the ranges certified so far (Ω ∈ [0.45, 0.52], D ∈ [1.40, 1.55]). ν = 2/65 throughout.

## 1. μ̄_k (12 §5.1, 17 item 8) — cert/N01_mu_cert.py, PPL_OM=0.42

**Monotonicity in Ω: PROVED for the bound the script certifies.** The script certifies U_k ≥ μ̄_k, and U_k depends on Ω only through α = Re√(A² + ikΩ/ν) and κ = α − A (A = 1/2ν).
- Re√(a + ib) is strictly increasing in b > 0 for a > 0, so α and κ both increase in Ω.
- The prefactor ∝ α^{-1/2} decreases, and the integrand's only Ω-dependence is e^{−κr} with r > 0, which also decreases.
- So U_k(Ω) is decreasing in Ω. The crude tail B(K, Ω) is decreasing too: y = √(KΩ/2ν) increases, and the 1/Ω prefactor decreases.

Hence evaluating at the lower endpoint Ω = 0.42 covers the whole of [0.42, 0.52]. No box cover is needed.

The run was done in three parallel chunks, each ≈ 30 s (logs in the session scratchpad; each can be rerun with `PPL_OM=0.42 python3 cert/N01_mu_cert.py mu K k0`):

| chunk | bound |
|---|---|
| k = 1..11 | ≤ 2264.60 (k = 1; κ₁ = 0.00542) |
| k = 12..22 | ≤ 25.90 |
| k = 23..44 | ≤ 13 |
| crude tail, k ≥ 45 | ≤ 745.19 |

**sup_{|k|≥1, Ω∈[0.42,0.52]} μ̄_k ≤ 2264.6.** Status: COMPUTED-RIGOROUS (arb).

**12's 1.85e3 NO LONGER HOLDS.** The new bound is **2.27e3**. max(C_flux, sup μ̄) = 3.82e3 is unchanged, because C_flux still dominates, so ‖𝓛⁻¹‖_ext in 12 is unaffected. Only where μ̄₁ enters alone (12 R7(v), the Ω-class component of ‖A‖) does the budget rise by a factor of 1.23.

## 2. Group A far wake (03) — scripts/agrp_r8c.py, PPL_NU=2/65, config λ₀ = 0.95, R = 6 (FINAL)

The chain depends on D only through A = D/√(4πν) and ε₀ = A/√R₀. Every step is monotone in ε₀: thresholds ε₀C < ½, the (1 − ε₀T)⁻¹ factors, and a_g increasing in ε₀. So the constants are monotone in D, and D = 1.55 is the worst end.

R₀ = 300 is a sed copy of r8c with R0 = arb(300). Each run takes < 60 s. The numbers are the transferred-norm row.

| R₀ | D = 1.35 | D = 1.55 (reproduces 03) |
|---|---|---|
| 200 | Γ 1.693, Γ_g 4.013, Γ₁ 2.394, b0_A 18.16 | Γ 1.863, Γ_g 4.685, Γ₁ 3.389, b0_A 29.20 |
| 300 | Γ 1.532, Γ_g 3.252, Γ₁ 1.810, b0_A 12.24 | Γ 1.635, Γ_g 3.749, Γ₁ 2.137, b0_A 15.52 |

Status: COMPUTED-RIGOROUS at the endpoints. Monotonicity in D is by the structural argument above (not re-proved line by line). Both endpoint values bracket 03's D = 1.4645 row, as they should. **03's bracket values still hold. Nothing changes.**

## 3. Other Ω-dependent constants (19, 20, 12, 13)

These are all INDICATIVE upstream, so they are rescaled here rather than re-certified. The factor is 0.45/0.42 = 1.0714, or √ of it, which is 1.0351.

| constant | Ω-dependence | old (Ω = 0.45) | new (Ω = 0.42) | status |
|---|---|---|---|---|
| 20 table: f→d½, f→e, m→e, G→e, all Höl rows | 1/Ω × kernel masses (these decrease in kΩ) | as printed | ≤ ×1.0714 × (masses at effective k' = 0.933k) | INDICATIVE; recompute with 20 §7 arb (List I #6) at Ω = 0.42 |
| 20: G→d½, m→d½, f→b | 1/√Ω | 32.0 / 23.3 / 20.3 | 33.1 / 24.1 / 21.0 (+ mass shift) | INDICATIVE |
| 20 e-block (θ*) | via the rows | 1.52e3 | ≈ 1.63e3 | INDICATIVE |
| 21 §3.5 drift q_k = 2.451G/(\|k\|Ω)(1+Γ_slip) | 1/Ω | 0.46 | 0.49 | INDICATIVE; still < 1 |
| 19 D_pt, D_fl, c_Γ(K) | 1/Ω, 1/√Ω | c_Γ ≈ 4e-3 | ≈ 4.2e-3 | INDICATIVE |
| 19 q̂(K), K_GP | q̂ ∝ (KΩ)^{-1}, (KΩ)^{-1/2}, with P_i*(γ_K ∝ 1/(KΩ)) | K_GP 268 (C₀ 1.5, C_osc 0.25) | ≈ 268/0.933 ≈ 287 (q̂ depends on KΩ only) | INDICATIVE rescale; certified rerun below → POD |
| 13 K* = (2C_U N₁)²/(νΩ) | 1/Ω | 1.4e3–3.7e3 | 1.5e3–4.0e3 | INDICATIVE |
| 13 N₀, N₁ | Ω-free | 1.7386, 2.3901 | same | unchanged |
| 12 C_flux 3.82e3 | k-uniform, Ω-free per 12 §5 | 3.82e3 | same | unchanged |
| 20 κ_R = sup_D W | geometric | 142.5 | same | unchanged |

Note on q̂: it depends on (K, Ω) only through KΩ, since γ_K = C₀²/(νKΩ) and the prefactors are (KΩ)^{-1} and (νKΩ)^{-1/2}. So K_GP(0.42) = ⌈K_GP(0.45)·0.45/0.42⌉ exactly, given the same P_i* grid.

tail_gp2_cert.py at Ω = 0.42 timed out at 60 s in the sandbox (K = 250, 300). Pod command:

```
cd final_proof/scripts && for K in 250 287 300 400 600; do python3 tail_gp2_cert.py $K 0.42 1.5 2.5 0.25 0.001 0.02; done | tee ../cert/tail_gp2_cert_om042.log
```

## Verdict
- μ̄ sup: 1.85e3 → **2.27e3** (certified; 12 and 02 must be updated).
- Group A: unchanged over D ∈ [1.35, 1.55].
- 19/20/13 Ω-constants: ≤ 7.2 % worse (INDICATIVE rescale).
- K_GP: 268 → ≈ 287.
