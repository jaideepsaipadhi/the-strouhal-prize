# 287. defect_dd synced to the 0F m = 0 edge; dd_bounds widened to GAL_R

> **2026-10-01 — v67: production BC is DTN (309); 0F statements superseded.**

Inputs: 240 (§0 item 1, §1: 0F SETTLED, c₁ = 1.34235915305), 241, the v62 gal_bc patch (`gal_bc.py.bak_v62`, `tests/test_gal_bc_0F.py`).
Backups: `scripts/gal/defect_dd.py.bak_v62`, `scripts/gal/dd_bounds.py.bak_v62`, `scripts/gal/BASIS_SPEC.md.bak_v62`.

## 0. Verdict
| item | status |
|---|---|
| 1. `defect_dd.closure_rows` m = 0 row B | **DONE.** New `_m0_swirl`: under `gal_bc.m0_edge()` = 0F (default) the m = 0 column of row B is R·ψ₀′(R) (= `Rx·T1[:, M]`, table R); DTN keeps the table row. Applied in both branches (symbol ring and exact DtN `"L"`). All backends (dd, arb, abs) go through it, so the certificate's T_R and the arb reference follow the mode too |
| 2. `dd_bounds.py` r-range | **DONE.** `RDOM = GAL_R` (default 100). Uses: dd_recip sample range [1, R] (+ endpoint R), test meshes of gauss / nodepert / tables / runtime. `runtime-prod` already took its mesh from `gal_core._core_for` (GAL_R). `prod_bound`'s `b2 = 100` is a coefficient norm, not a radius — unchanged |
| 3. BASIS_SPEC §3 | **DONE.** Row "LIFT q = 1, m = 0" now states 0F (R ψ₀′(R) = 0) as default, cites 240 §0/§1 and 241, keeps DTN as the pre-v62 option |

## 1. Tests
- `tests/test_defect_dd_0F.py` (22/22, 7 s): both modes, two sizes: float gal_core (gal_bc rows) vs arb defect_dd, all rows and the m = 0 q = 1 row, < 100 u T_R; dd vs arb m = 0 row rel ≤ 1e-29; 0F row == R ψ₀′(R) (rel ≤ 7e-17); DTN row differs (not vacuous); 0F and DTN differ only in the m = 0 q = 1 rows; plus a GAL_R = 200 core. Against the **pre-patch** defect_dd the 0F sync fails (err/(u T_R) ~ 3.5e18), so the test detects the old row.
- `tests/test_dd_bounds_R.py` (15/15, 12 s): GAL_R ∈ {100, 200, 300}: RDOM and mesh endpoint = R; sections prim, gauss, runtime, tables pass their internal asserts (dd_recip ≤ 0.49 u² vs proved 2 u²; runtime dd−arb/bound ≤ 2e-3).
- Regression: `test_defect_dd.py` 37/37, `test_gal_bc_0F.py` 24/24.

## 2. Caveats (honest)
- `sec_prod`'s indicative constants (a₁, a₂, b₁, b₂, T_R calibration) were calibrated at R = 100 and are **not re-derived** for R = 200/300; the certificate uses `runtime`, which is R-aware. Runtime T_R grows ~linearly with R at the test size (199 → 399 → 599); bounds still hold with margin ~10³.
- `defect_dd.selftest` and `dd_tables`' `R=100.0` defaults are untouched; production paths pass `core.basis.nodes[-1]`.
- `gal_bc_k1patch.py`'s docstring still says closure_rows is "NOT covered" (refers to its own k = 1 patch; not audited here). gal_bc's v62 comment was updated to say defect_dd is covered.
- The 0F choice itself rests on 240; the DtN-edge alternative remains OPEN for m ≥ 1 (240 §0).

## Referee (v62)
**ACCEPTED** (bookkeeping; not independently rerun). The changes are consistent with 240's 0F choice and the test coverage is adequate. The sec_prod constants at R = 200/300 are not re-derived (noted in the doc); they are non-certifying.
