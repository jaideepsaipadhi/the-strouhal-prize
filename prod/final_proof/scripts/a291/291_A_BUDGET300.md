# 291 — Group A budget at R₀ = 300 with the rigorous κ (282) and the 600×2400 T (v62a)

Parameters: ν = 2/65, D = 1.47 (worst end; Lemma M), QT = 0, core R = 7, rows are the IND stand-ins scaled by κ = 1.266552 (282).
Run (≈2 min, OMP 1): `bash scripts/a291/run291.sh`. It uses `chain272.py` / `comp272.py` (copied from the 272 scratch, unchanged) and `assemble291.py` (python-flint arb).
Arithmetic class: chain/tail are float on arb inputs (same class as 270/272). The final sums and ln B are arb on those decimals.

## 1. ln B threshold (273 §1.3) with T from G_V 600×2400 (arb, v62a)
Threshold ln B < (133.9 − ln T)/2.

| τ | T (was) | ln B < (was) | margin to 237 budget ln B < 64.0 |
|---|---|---|---|
| 1 (the row C_g uses) | **313.92** (334.9) | **64.0754** (64.0431) | **0.075** (was 0.04) |
| 0 | 239.28 (272.1) | 64.2112 (64.1469) | 0.21 |

- Adding +0.81 for arb E_max gives 64.89 / 65.02.
- Status: **CLOSED arb, conditional**. Both rows are still conditional on a_U + sup|w_A| ≤ 0.033 (δ̄ = 0.2; 257 R3 OPEN).
- The margin is still thin.

## 2. Z2 at R₀ = 300, D 1.47

| summand | 272 (κ IND 1.033 / b0_A 14.40) | **291 (κ 1.2666 / b0_A 15.954)** | status |
|---|---|---|---|
| Z2_par (268) | 1372.6 | 1372.6 (κ-independent) | arb |
| Z2_00 = b0_A·C_M/√R₀ | 1.545 | **1.734** | float on arb |
| Z2_def (r8b) | 7.47 | **10.483** | float on arb, std ρ_q |
| tail [6, 57], (t, t₂) = (1, 1) | 248.6 | 248.6 (independent of κ: Z2_par, ε₀) | IND, (t, t₂) POD |
| core ((1+0.538)² − 1)·(Z2_00 + Z2_def) | 12.3 | **16.7** | REDUCED |
| **Z2** | 1642.5 | **1650.10** (+0.5%) | REDUCED |

- Note on 272's baseline: 272's table used the κ = 1 Z2_00 (1.545), not the 1.033 value (1.565).
- The loop is 0.3018, which reproduces 282.

## 3. Y requirement: Y ≤ (1−Z1)²(1−η)/(4·Z2·b)

| b | Y_max/[(1−Z1)²(1−η)] (was) | pass iff (1−Z1)²(1−η)/K_tr ≥ 3.3e-7/Y_max |
|---|---|---|
| 260 (as carried) | 5.827e-7 (5.85e-7) | 0.566 |
| 294 (log-extrap. at Re 47.86, IND) | **5.153e-7** (5.18e-7) | **0.640** (K_tr ≤ 1.56 at Z1 = η = 0) |

## 4. NK condition, group A, R₀ = 300
The condition in the 270/272 normalisation is 4·b·Z2·Y < (1−Z1)²(1−η). That is the (1−Z0−Z1)² > 2Z2Y form, with Z0 absorbed into η and the A† bound in b.
- The **Z2 side** is now fixed at Z2 = 1650.1 and b ≤ 294 (IND).
- With the C3 stand-in Y_A = K_tr·Y_int, Y_int ≈ 3.3e-7, the condition holds iff **(1−Z1)²(1−η) ≥ 0.640·K_tr**.
  - Example: at Z1 = 0 it holds iff η ≤ 1 − 0.640K_tr. For K_tr = 1 that is η ≤ 0.36.
- **Not a closed NK check.**
  - Y_int is a stand-in, and K_tr is POD.
  - Z1 is 0 only for the diagonal block; the off-diagonal core↔tail terms are OPEN (248).
  - η is unmeasured.
  - b at Re 65 and R₀ = 300 is POD (`d3cert65.py`).
  - The 282 flux flag (d₂ uses the gap bound on non-flux-free k) leaves d₂ and the loop REDUCED, and it feeds Z2_def through a(τ₀).

## 5. Status
| item | result | status |
|---|---|---|
| ln B (τ = 1 / 0) | < 64.075 / 64.211, margin 0.075 | CLOSED arb, conditional on a_U |
| Z2_00 / Z2_def / core | 1.734 / 10.483 / 16.7 | float on arb / REDUCED |
| Z2 | 1650.1 (+0.5% vs 272) | REDUCED |
| Y_max | 5.15e-7·(1−Z1)²(1−η) at b 294 | REDUCED × IND (b) |
| NK inequality | needs (1−Z1)²(1−η)/K_tr ≥ 0.640 | OPEN (Y, Z1 off-diagonal, η, b POD) |

Net: the rigorous κ costs only 0.5% in Z2 and Y at R₀ = 300. The new T widens the C_g margin from 0.04 to 0.075. No verdict changes; R₀ = 300 stands.


## Referee (v63, 2026-10-01)
ACCEPTED_WITH_NOTES.
- Z2 1650.1, ln B margin 0.075, and the threshold 0.640·K_tr are accepted (REDUCED).
- **Corrections from later docs:**
  - (i) The a_U conditioning is 0.0633 at R₀ = 300, not 0.033 (292 §1).
  - (ii) b0_A is now 19.37 (293), not 15.954. Rerun Z2_00/Z2_def: the expected Z2 change is a few %, but the threshold must be recomputed.
  - (iii) §4's "(248)" pointer is stale (294).
