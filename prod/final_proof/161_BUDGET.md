# 161 — The Y (defect) budget in one norm, per k band, as a function of σ₃ and ‖C_k‖, and the resolution it requires (round v28, item 6)

2026-09-29. Inputs: 140 (norms, ‖C_k‖, L = S_∞, Y/packed), 141 (decay data, `res_model.json`), 138 (σ₃ at R₂ = 100), 116 (Thm 116-1), 127 (σ₃ exact, R3). **154 was not present at run time.** So this doc uses the fallback: X = ‖ζ‖_{L²} (140 §1, k = 0 weighted a = ½), Y = 140's projected-L² residual norm, core edge = Oseen-DtN at R₂ = 100. 02 and scripts/gal are NOT edited. Everything here is IND (float or model) unless marked.

| script | log / json | content | time |
|---|---|---|---|
| `scripts/bud_budget.py [σ_core] [C_core]` | `bud_budget.log/.json` | per-band budget formula; grid over σ₃ ∈ {60.5, 44, 20, 7.9, 4.97} × C_core ∈ {470, 3000, 1.72e4} × wake factor f ∈ {1, 1.3}; M, Δp, K, and the packed \|R\| they need | < 1 s |
| `scripts/bud_levers.py` | `bud_levers.log` | single-factor levers, plus checks on where the defect is booked (radial) and which norm conversion is used (time) | < 1 s |

## 0. Verdict

1. **Budget formula [PROVED form, from Thm 116-1 in X-space form].** Let A₃ act band-diagonally with gain G_b := ‖C_b‖σ_b on band b, and let G_max := max_b G_b. Then the NK condition reads

   ‖(G_b Y_b)_b‖_{ℓ²} ≤ (1−Z)²/(2L·G_max).

   With shares w_b (Σw_b² = 1) this gives the per-band budget

   **Y_b^max = w_b(1−Z)²/(2L·G_max·G_b).**

   140's uniform budget replaces G_b by G_max in every band. Here the core band is the G_max band, so the core budget equals 140's number. **Every other band gains the factor G_max/G_b ≈ 10⁴–10⁵.**

   Plug-in: σ_core and C_core are free parameters, which is where W9/W7 enter. The other bands take C = 16.7 / 8.2 / 4.75 / 4.75 (140) and σ₃ = 3.73 / 3.2 / 2.77 / 2.77 (138). Constants: Z = 0.5, L = 5.56, w_core = 0.99.

2. **Budgets (Y-norm) at σ₃ = 60.5:**

   | C_core | Y_core | Y_{9–16}, Y_{17–K} | packed \|R\| allowance |
   |---|---|---|---|
   | 470 | 2.8e-11 | 4.2e-9 | 1.1e-9 |
   | 3000 | 6.8e-13 | 6.6e-10 | 2.8e-11 |
   | 1.72e4 | **2.1e-14** | 1.2e-10 | **8.4e-13** |

   General scaling: Y_core ≈ 0.011/(L·C_core²·σ_core²), valid while the core band is the G_max band.

3. **Resolution required (141's decay models, converted to Y at 0.0173 per raw unit):**
   - **K = 19–22.** 141 had K = 28, but the time tail sits in the k > K band, whose gain is small. Under the uniform budget K = 28 is reproduced.
   - **Radial: doc80 as tabulated is enough (Δp ≤ 0)** if the radial defect is booked to the band where 141 puts it (worst harmonic k = 9). If instead all of it is booked to the core, the last elements need Δp = +8 at the worst corner; this is the robustness check.
   - **M = 257–299 for f = 1 and 197–230 for f = 1.3.** The angular defect is a far-wake core-band defect (k ≤ 2 carries the |c|_k mass), so it pays the full core budget. **M is the only binding direction.**
   - **Minimal size: doc80, M ≈ 300 (f = 1) or 230 (f = 1.3), K = 22, p as tabulated (+8 on the last two elements to be safe).** Galerkin packed \|R\| must be ≤ 8e-13 … 1e-9.

4. **Which single factor most improves the budget** (`bud_levers.log`, base σ₃ = 60.5, C_core = 1.72e4):

   | lever | budget gain | M_need (f = 1) |
   |---|---|---|
   | C_core 1.72e4 → 470 | ×1340 | 299 → 257 |
   | **σ₃(k = 1) 60.5 → 7.9 (bordered-Floquet ρ_R′ = O(1), restores 127-Y)** | **×59** | 299 → 276 |
   | σ₃(k = 1) → 4.97 (k = 1 no worse than k = 2) | ×148 | 270 |
   | C_core → 3000 | ×33 | 279 |
   | L ×10 sharper | ×10 | 286 |

   **The largest actionable lever is σ₃ at k = 1.** It enters as σ² in the core and again through G_max. It is a proof or design item (138's "minimal missing input"): the bordered-Floquet reflection.

   C_core has the larger range, but it is a measurement, not a lever. It is still OPEN (140 §2.3), and its unknown value is the largest uncertainty in the budget (×1340).

   **Honest caveat:** because the angular tail is Gaussian, M depends only on √log of the budget. Even ×10³ buys only about 40 in M. The wake-width factor f (1 → 1.3: M 299 → 230) moves the resolution more than any budget lever does. The obstacle stays 141's: Newton at doc80 with M ≳ 230 costs about 3 TB.

## 1. Details
- Band attribution:
  - The angular defect is booked to bands in proportion to |c|_k (140: 1 / 0.028 / 7e-4 / 3.4e-6 / 8e-9), which puts essentially all of it in the core.
  - The radial defect goes to band 9–16 (res_model `doc80_worst` = k 9, r 97.4, p 18).
  - The time tail goes to band 17–K.
  - The core's Y is split √2 between the Galerkin residual and the angular defect.
- σ₃ for k = 5–8 is interpolated (3.2). C and σ for k > 16 are frozen at the k = 16 values.

## 2. Status
| item | status |
|---|---|
| One-norm per-band budget formula | **CLOSED (PROVED form)**, §0.1 |
| Budget as a function of (σ_core, C_core), grid | **REDUCED (IND)**, bud_budget.log |
| K, radial p not binding under the per-band split | **REDUCED (IND)**: K = 19–22, Δp ≤ 0 (≤ +8 in the robustness check) |
| M requirement | **REDUCED (IND)**: 257–299 (f = 1), 197–230 (f = 1.3) |
| Best lever | **CLOSED (analysis)**: σ₃(k = 1), ×59–148; C_core is the dominant unknown |
| 154's norm | **OPEN**: rerun `bud_budget.py` with 154's constants once they exist |

## 3. Self-referee
- **R1 (edge).** The C_k values are 140's Dirichlet-edge numbers used as proxies for the DtN edge that was asked for. They were not rerun (140 R1). For k ≥ 2 they are expected to change by O(1); for the core they may change by more.
- **R2 (conversion).** The factor Y = 0.0173·raw is measured on pol_k16's residual, not on truncation defects (140 R5). The scaled conversion (0.239) changes K by only 1. The angular and radial models are in raw units.
- **R3 (G_max = core).** This assumption holds whenever C_core·σ_core > 62. If W9 returns a small bordered core, the k = 3–4 band becomes G_max, and the formula still applies as written.
- **R4 (w_b).** w_core = 0.99 is a choice. Setting w_core = 1/√5 would cost ×2.2 in Y_core, i.e. about 3 in M.
- **R5 (models).** Every resolution number inherits 141's pre-asymptotic caveats: a root that is itself unresolved, and a Gaussian wake model that is heuristic.
- **R6 (L).** L = S_∞ is a Lipschitz constant on the discrete space only (140 R3).
