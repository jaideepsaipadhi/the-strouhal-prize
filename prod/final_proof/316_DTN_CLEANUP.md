# 316 — v68: DTN cleanup of 311 item 8 (K* rescale, m = 0 band constants, 249 c_z)

> **v69 (doc 344):** §2 is superseded. The arb DTN-edge m = 0 inputs are now certified, and the gate gives x·y(120) = **1.6802** ≤ 2.0 (not 1.4049).

2026-10-01. Input: 311 §1 and §3 plus its Referee notes. Every edited file has a `.bak_v68` backup.

## 0. Verdict
| Item | Result | Status |
|---|---|---|
| K* in 276/285/290/294 | Rerun (sweep276 now defaults to the DTN row). **K* = 1.5175·10⁶ (W2) / 2.3658·10⁶ (W0)**, i.e. ×1.088 / ×1.090 as predicted | DONE (as 260) |
| 253 | It has **no K* quote**: the 2.1701 at l.80 is Γ₁. Nothing to rescale | n/a |
| m = 0 band constants (211/239/244), DTN | FD OUT=N vs OUT=D: the increase is **≤ 2.9 %** (table §2) | REDUCED (IND) |
| **Band D gate x·y(120)** with all m = 0 inputs ×1.03 | **1.4049 ≤ 2.0** (0F: 1.3243). Margin s = 1.2234 at 2.0, 1.3868 at 2.5. ×1.05 gives 1.4600 | **PASSES** (REDUCED, same status as 286) |
| 249 m = 0 c_z under DTN | c₀ ≤ √2 · 7.8764 = **11.139 < 12.8852**. c_z is unchanged | PROVED |

## 1. K* rescale (`scripts/sweep276.py`, 5 s)
- `sweep276.py` referenced a deleted sweep260 key, so it crashed after v67. Fixed: it now reads env `V260`, defaulting to the DTN row (`.bak_v68`). The 0F row reproduces 1.3942e6 / 2.1702e6.
- The 0F row's dw_loc changes from 0.3819 to 0.3687. This is the global E_RING caveat of 311; K* is unaffected.

| at K* (DTN) | W2 | W0 |
|---|---|---|
| K* (x·y ≤ 2.5) | 1.5175e6 | 2.3658e6 |
| C₄ | 0.6542 | 0.5834 |
| dw_loc / λ_𝒪 | 0.3598 | 0.3167 |
| flux slot, θ_𝒪 = 1 (276) | 1.198e-4 | 9.59e-5 |
| Δw_tot, θ_𝒪 = 1 (276) | 0.1440 | 0.1268 |
| flux slot, θ_𝒪 = 30.6462 (285) | 3.670e-3 | 2.936e-3 |
| Δw_ee^tail (285, λ_𝒪 0.4) | 0.1476 | 0.1296 |

Inline "v68" notes were added to 276 (top note plus 6 lines), 285 (top note plus 4 lines), 290 (2 lines) and 294 O14/O15. All the moves are favourable: K* goes up and Δw goes down.

## 2. m = 0 band constants on the free edge
The arb scripts (arb244/k239/k244/k259) hard-wire the Dirichlet-edge kernel. They have no edge switch, so an arb DTN rerun needs new code. That is not a pod job.

`mid211.py` does have the switch (`OUT=D|N`, test φ(R) clamped/free). It was run on 2 CPUs in a few minutes:

| layout, k | N₀ | N_g | N₁ | N_U | y_S |
|---|---|---|---|---|---|
| core 120 (hx 4e-3) | +0.24 % | +2.74 % | +2.85 % | +2.88 % | +2.85 % |
| core 1e3 | +0.10 % | +2.74 % | +2.85 % | +2.90 % | +2.84 % |
| core 1e5 (hx 2e-3) | +0.03 % | +2.75 % | +2.84 % | +2.92 % | +2.84 % |
| ext 120 / 160 / 1e4 (R 1000) | +0.30 / 0.26 / 0.07 % | — | +1.16 / 1.15 / 1.12 % | = N₁ | — |

The commands were `OUT=D|N python3 mid211.py 0.004 0F 120 160 1000`; the ext runs used `R=1000 RCP=20 RC=24`.

The inflation is a uniform output-norm effect: the free test space gives a larger H⁻¹ dual. It is not an exponentially small edge term.

The gate was rerun with `bound286.py`, which has a new env `M0SC` scaling every m = 0 hat (N₀, N₁, N_U, N_g) and y_S. The default is 1, and the file is backed up as `.bak_v68`. The run is the 286 §3 command with `M0SC=1.03`:
- K = 120: y 1.0843, x 1.2958, **x·y 1.4049**.
- M0SC = 1 reproduces 1.3243 exactly.

Still owed (for CLOSED): an arb kernel with a free outer edge in arb244/k259, i.e. a test φ(R) free. That means dropping the constant in Cov/dist and changing yh, then rerunning the k259 covers. Each cover is ~1 min, so it fits on the box once the code exists. Top notes were added to 211, 239, 244 and 286.

## 3. 249 m = 0 c_z under DTN
The identity ‖V′+V/r‖ = ‖∇v‖ uses V(R₂) = 0. With a free edge, ‖V′+V/r‖² = ‖∇v‖² + V(R₂)². Instead, use Cauchy–Schwarz:

  |⟨φ, V′+V/r⟩| ≤ ‖φ‖(‖V′‖ + ‖V/r‖) ≤ √2‖φ‖‖∇v‖ for any edge.

This drops the dist(φ, 1) refinement. With this, c₀ ≤ √2 · c₀^cert, where c₀^cert is the certificate value. The rerun `pi1zk249_arb.py 5 600` gives c₀ ≤ 7.8764064, so c₀ ≤ **11.1390**. That is below the binding m = 1 value 12.8852, which is edge-independent (311 §3.7). **c_z = 12.8852 stands.** The ψ₀ reduction (Leray, L²) does not involve the Y_c edge.

## 4. Remaining from 311
- The arb free-edge m = 0 kernel (§2).
- `meta['bc_m0']` plus the mismatch refusal.
- Re-solving the ladder300 checkpoints.
