# 311 — v67 switch: production m = 0 edge is DTN (309). Constants, notes, code default, 0F dependencies

2026-10-01. Input: `scripts/a309/309_CORE_DTN.md` §1.2–§1.4. Backups: every edited file has `.bak_v67`.

## 1. Constants updated (C², DTN / edge N)
- c₁ 1.34647429487 (0F) → **1.41259776637 ± 1.1e-12**; ‖Π₂‖₀ → 1.6028693; e-row E_RING 0.202013 → **0.194099**.
- Exterior K* (x·y ≤ 2.5) **1.5175·10⁶ (W2) / 2.3658·10⁶ (W0)**; x·y ≤ 2.0: 2.3118·10⁶ / 3.6203·10⁶; monotone; Δw/λ at K* 0.3598 / 0.3167.
  These come from rerunning `scripts/sweep260.py 0.4355` and they match `c1sweep309.log` exactly.
- sweep295 rerun (c_z sensitivity, DTN c₁):

| c_z | W2 | W0 |
|---|---|---|
| 249.5 | 3.298·10⁶ | 4.890·10⁶ |
| 12.8852 | 1.5175·10⁶ | 2.3658·10⁶ |
| 10.7488 | 1.5020·10⁶ | 2.3434·10⁶ |
| 0 | 1.4235·10⁶ | 2.2317·10⁶ |

Edited:
- `105_PARAMETRIX.md`: l.365 c₁ and l.372 x-formula c₁ + K*. l.363 Y_c "0F" marked superseded. 105 also carried the stale C¹ value 1.342359.
- `260_RING_C2_ZK.md`: §0 c₁ / e-row / K* rows, the adopted K* table row, and the closing summary. The 0F values are kept, labelled superseded.
- `295_LEAK_241T.md`: §0 K*; §1 table with the DTN values in parentheses.
- `scripts/sweep260.py`: new adopted row with c₁ 1.412598; the old 0F row is kept and relabelled; E_RING = 0.194099.
  Caveat: E_RING is global, so the historical rows' dw/λ column now uses 0.194099. Their K* columns are unaffected.
- `scripts/a295/sweep295.py`: base c₁ is now 1.412598.
- `scripts/gal/BASIS_SPEC.md` §3 LIFT m = 0 row.

Not edited (historical, per 309 table): 249, 257–259, 225–231, 02 ledger. K*-downstream docs 276, 285, 290, 294, 253 need rescaling by ×1.088 (W2) / ×1.090 (W0). Each of those is its own sweep, and none was rerun.

## 2. Notes and code
- The note "v67: production BC is DTN (309); 0F statements superseded" was added at the top of: 105, 238, 239, 240, 241, 249, 260, 287, BASIS_SPEC.md, a306/306.
- `gal_bc.m0_edge()` now defaults to **DTN**, with the comments and docstring updated. The `defect_dd` docstring and the `jcheck.py` usage line were updated to match.
- `ladder300.sh` now exports GAL_BC_M0=DTN, closing 309 §1.4's ladder item.
- Tests: only the default expectation changed (0F → DTN). In `test_gal_bc_0F.py`, the old check set the env before testing the "default"; it now pops the env first.
- Results: `test_gal_bc_0F.py` 24/24 and `test_defect_dd_0F.py` 22/22. Both modes are exercised.
- Still owed (309 §1.4): `meta['bc_m0']` in the checkpoints, and a mismatch refusal.

## 3. What actually depended on 0F
1. **c₁ / Y_c chain (240, 241, 249, 260)**: the m = 0 entry used the Dirichlet edge D. This is now replaced by edge N (§1). m ≥ 1 is unchanged.
2. **249 m = 0 c_z reduction** ‖Π₁z‖_{Y_c,0} ≤ ‖χ₁ψ₀‖ was derived for 0F. It is unverified for the free edge. It matters only if the m = 0 value exceeds 12.885.
3. **m = 0 mid-K/band constants computed "in 0F"**: 211 (N₀ 3.85, N₁ 10.4, N_g, N_U at m = 0), 239 (k-uniform m = 0 0F frozen-Stokes bounds), 244 (C² cut m = 0), and the dependent band closures (ledger v52: 211 x·y ≤ 0.99 at K = 120; 210/214 "0F N₀/N₁"; 217 loop2 in 0F).
   These are m = 0 test-space constants with the Dirichlet swirl edge, so **they need a DTN/free-edge recompute**. Free-edge values are expected to be larger, as for c₁.
4. **306 T2-d (r_0F)**: deleted under DTN (309 Lemma 1). That holds only once provenance is recorded.
5. **Existing checkpoints from ladder300 (0F)** and any certificate built on them are not production-convention objects. They should be re-solved, or the run should record its convention.
6. **287 / defect_dd 0F path**: still correct as a mode. It is just no longer the default.
7. m ≥ 1 rows, row A/B, c_ee, e_out, and c_z at m = 1: **edge-independent, unaffected**.

## Referee (v67, 2026-10-01): ACCEPTED_WITH_NOTES
- Reran `scripts/sweep260.py 0.4355`. The DTN row reproduces K* 1.5175e6 / 2.3658e6 (xy≤2.5) and 2.3118e6 / 3.6203e6 (xy≤2.0), with dw/λ 0.3598 / 0.3167. c₁ 1.41260 is consistent with 309.
- Notes:
  - The downstream K*-dependent docs (276, 285, 290, 294, 253) have not been rescaled.
  - The m = 0 free-edge constants (211, 239, 244 and the band closures) still carry Dirichlet values and need recomputing.
  - The 249 m = 0 c_z reduction is unverified under DTN.
  - The meta refusal for mismatched conventions is still owed.
