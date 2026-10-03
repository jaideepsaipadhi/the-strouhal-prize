# 317 — defect_dd carries the exact k = 0 arb DtN row (closes 313 S6)

2026-10-01. Continues 313 (§4 "do not run defect_dd with GAL_DTN_K0=arb", S6 "owed, script-sized"). Labels as in 313.

**Code edited** (backups `*.bak_v68`):

| file | change |
|---|---|
| `gal/gal_bc.py` | `Closure.k0_table()` also keeps the entrywise radius `Xrad`. New method `k0_table_rad()` returns (X₀ mid, Xrad). No change to any row |
| `gal/defect_dd.py` | `closure_rows`: the refusal is removed. Under `GAL_DTN_K0=arb`, the k = 0 row B is **R(ω_r − X₀ω)**, from the closure table `"X0"` (new `_k0_row`). This is applied after the symbol or exact row and before `_m0_swirl`, which is the same order as `gal_bc.rows`, so 0F still overrides the m = 0 column. If the tables lack `X0` while in arb mode, it raises (no silent mismatch). `DDDefect.closure_dd` adds `X0 = {c: (X₀ mid, 0, 0, 0), rel: 0, abs: max Xrad}`. `arb_reference` adds the **full balls** acb(X₀ ± Xrad entrywise). New helper `k0arb_table(M, R, Re)` takes the table from `gal_bc.closure_for(...)`, i.e. the solver's own file. **`compare()` fix:** `(re²+im²).sqrt()` gave NaN when a component ball straddles 0, which happens now that X₀ has a radius. It now uses `abs(acb(re, im)).upper()` |
| `gal/dd_bounds.py` | `"X0"` added to `LINEAR_FLUSH` |
| `gal/tests/test_defect_dd_k0arb.py` | new (below) |

## 1. How the error is carried

**R_exact is defined with the true X₀.** The dd/abs pipeline uses X₀,mid, and |X₀ − X₀,mid| ≤ Xrad ≤ ε_X0 := max Xrad entrywise.
- ε_X0 = 7.9·10⁻¹⁶ at the M = 4 test table.
- ε_X0 = **8.83·10⁻¹⁶** at the production table M = 128, R = 300 (sha256 prefix `4ab3844feb2a8fde`).

**Bound.** Row B is linear in the trace, and X₀ enters each monomial once. So the existing flush mechanism of `runtime_bound` (92 §6.4) applies unchanged:

  T_flush ⊇ ε_X0 · P(X₀ := 1), with |X₀| + ε_X0 also in the ABS graph T.

- This is conservative: P(X₀ := 1) is charged on every row.
- At k = 0 it is of size ε_X0 · R · ‖ω_0‖₁ per row, i.e. 10⁻¹³-level relative to |R|. That matches 313's r_DtN,0 ≤ R‖Xrad‖‖ω_h,0‖.

**Depth count.** The k = 0 chain (trace → ω → X₀ contraction over N → ·R) is not longer than the symbol chain (trace → ring E → E⁻¹) already counted in `L_cl = 21 + Ln + 2LN`, and X₀ is an exact float input. `depth_count` is therefore unchanged.

## 2. Test (`tests/test_defect_dd_k0arb.py`, log `a313/test_dd_k0arb317.log`, ~5 s): ALL PASS

**Setup.** One child process per (GAL_DTN_K0 ∈ {off, arb}) × (GAL_BC_M0 ∈ {DTN, 0F}), at K = 1, M = 4, E = 2, p = 6, R = 100. The table is built in-process (M ≤ 32).

**Each child checks:**
- **Float gal_core vs the arb defect_dd pipeline**, all rows: ≤ 17.8 u·T (DTN) and 51 u·T (0F).
- **Row B at k = 0, explicitly: defect_dd = gal_bc** (diff 2.4·10⁻¹⁶ in arb mode, 3·10⁻¹⁹ in off mode).
- **dd vs arb:**
  - off: rel 2·10⁻³¹.
  - arb: rel 1.8·10⁻¹⁷. This is the X₀ ball radius and is expected.
- **|R_dd − R_arb(balls)| ≤ runtime bound on all rows.** Worst ratio 1.0·10⁻² (arb) vs 1.9·10⁻³ (off), so the X₀ term is the one doing the work.
- **arb mode only:**
  - the closure tables carry X₀ bit-identical to gal_bc's table;
  - `eps_flush['X0']` equals max Xrad and is > 0;
  - ε_X0·P(X₀ := 1) is > 0 on the k = 0 row B and is ≤ T_flush there.
- **off mode only:** no X0 table and no flush term.

**Parent check.** Between off and arb, the residuals differ **only** in the k = 0 row B (max 8.3·10⁻², the symbol-vs-exact gap at M = 4). This holds in both M0 modes, and confirms the check is not vacuous.

**Regression:**

| test | result |
|---|---|
| test_defect_dd | 37/37 |
| test_defect_dd_0F | 22/22 |
| test_gal_bc_0F | 24/24 |
| test_dd_bounds_R | 15/15 |
| test_bc | 53/53 |
| test_core | OK |
| test_jac | OK |
| test_newton | OK |
| test_dns | OK |
| test_pc | PASS |
| a313/test_k0arb313 | ALL PASS |

## 3. Pod

Archive `/home/claude/k0arb68.tgz`, rooted at `cyl/prod/final_proof/`; untar at `/workspace`. It contains:
- `scripts/gal/gal_bc.py`, `scripts/gal/defect_dd.py` and `scripts/gal/dd_bounds.py`;
- the new test;
- the M = 128 table at **both** `scripts/a313/` and `scripts/gal/_dtncache/`.

313 §4's "do not run defect_dd with GAL_DTN_K0=arb" is **lifted**. Run the certificate on the re-polished `_k0arb.npz` with the same env as the solve (`GAL_DTN_K0=arb GAL_BC_M0=DTN GAL_R=300 GAL_RE=65`).

## 4. Self-referee
- **S1.** The certificate's X₀ is the identical file gal_bc loads: same `closure_for` key and the same `CACHE_DIR`. The test checks bit-equality.
- **S2.** The flush bound uses max Xrad, not the entrywise radius. That loses at most a factor of ~10 on 10⁻¹⁶ terms, which is immaterial.
- **S3.** Still owed from 309 §1.4: gal_checks/certinv must refuse a checkpoint whose meta `dtn_k0` differs from the process env. defect_dd does not read the meta, so a run with the wrong env evaluates the wrong row, and nothing stops it yet.
- **S4.** k ≠ 0 rows are untouched. dtn = 'exact' (M ≥ 350) is covered by the same `_k0_row` override, but it is **not exercised** at test size: auto mode there is the symbol.
