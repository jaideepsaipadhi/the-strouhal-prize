# FINAL300 — final R = 300 orbit on a graded mesh: one-shot script, acceptance, contingency

2026-10-02. Inputs: 351 §5 (regional targets), 350 (def350 per element, v85), 340 (resid340), 326 §5 (exact k ≠ 0 tables), 313 (exact k = 0 table), v86 `GAL_GRADE`.
Labels: estimates are IND unless a log is quoted.

## 1. `gal/final300.sh` (new)

```
SEED=/workspace/<graded-test newton>.npz GRADE=40,11 E=8 nohup bash scripts/gal/final300.sh > /workspace/final300.out 2>&1 &
```

**Parameters** (env):
- `GRADE=r_switch,h` (40,11) and `E` = the number of geometric elements on [1, r_switch]. E = 8 gives 8 + ⌈260/11⌉ = 32 elements, h = 10.83.
- `P=14 M=128 K=8 TOL=1e-11 PROCS=14 PCP=9 JCHECK=1 JC_HOURS=3 NEL=4 TARGETS=…`.

| step | what | notes |
|---|---|---|
| 0 | `tests/test_bc.py`, `a326/test_knz326.py` | regression, 2 min |
| 1 | seed | Priority: `$SEED` → newest `$W/*G40*11*.npz` → `R300_orbit_23_14_128_8_exact.npz` → `R300_orbit_23_14_128_8.npz` → `orbit300.sh` (DNS; geometric only, since gal_dns ignores GAL_GRADE). A geometric seed is prolonged to the graded spec by gal_newton (`prolong_gal`). |
| 2 | DtN tables | The k = 0 arb table is copied from a313 (or built with dtnk0_313). k = 1..8: an existing complete set is reused if its Ω\* is within 10⁻⁵ of the seed's Ω; otherwise `dtnk_326.py build 128 300 k Ω* 65 --deriv --procs=14`. |
| 3 | Newton | `GAL_DTN_K0=arb GAL_DTN_KNZ=arb GAL_DTN_KNZ_OMEGA=Ω*`, DTN edge (`GAL_BC_M0=DTN`), oseen PC, `--tol 1e-11`, under `/usr/bin/time -v`. The script prints maxRSS and wall time. |
| 4 | re-anchor | If \|Ω_final − Ω\*\| > 10⁻⁵ (326 S2), it rebuilds the tables at Ω_final and re-polishes from the converged npz. Expect 1–2 Newton steps. |
| 5 | `a350/def350.py --oob=…oob313 --json` | Per-element B_sm and B_nd are summed into 351's regions by element midpoint: rss(B_sm) + Σ B_nd, with N_E charged to the outer region. Each region gets PASS/FAIL. Every element with B_sm > 10⁻⁶ also gets a diag line (see §3.0). |
| 6 | `a339/resid340.py` | `R340_NEL=4`, window [200, 300]. PASS = "BOUNDARY-LAYER ARTEFACT … no". |
| 7 | `jcheck.py` | Capped at 3 h. PASS = worst (over directions) of the best-h relative error ≤ 10⁻⁷. |

- **Summary:** each check prints PASS/FAIL, then OVERALL. The exit code is 0 only if everything passes. The script also prints the downstream env line (b8/na326/loc351).
- **Default targets** (351 §5: S₂ = [3,6], pressure-free, regional) are 4.5e-7 on r 1–9, 2.2e-6 on 9–45, 1.6e-5 on 45–190 and 6.9e-6 on 190–300. They assume the 351 architecture. For the current architecture (S₂ = [20,30], Nečas) pass `TARGETS="1,9,4e-8;9,45,3.6e-7;45,190,1.7e-6;190,300,7.4e-7"`.

**Code changes needed by step 6** (v88; defaults unchanged, backups `*.bak_v88`):
- `a232/trace232.py` gets the env `TRACE232_ELEM` (element index; default is the last element).
- `a339/resid340.py` gets the env `R340_NEL`, a window over the last n elements.
- Why: on the graded mesh the last element is ~11 wide, but the old fit needs [XA, R−25], so a single-element window can never flag.
- Tested on `r300k4.npz`: the NEL=1 output is unchanged, and NEL=2 runs and spans [116,300].

### Cost on the 15-core / 66 GB pod (IND)
- **Newton.** n = 840 841 is the same size as the running graded test, so its `newton` log is the direct measurement for time and RSS.
  - Per element the size is the same as the 23-element geometric orbit; the total is 32/23 = 1.39× that run.
  - The PC is capped at 55 GB (`GAL_PC_CAP_GB`), with memcap 60.
  - Expect the time of the graded test from a converged seed: 3–6 Newton steps to 10⁻¹¹, against its from-geometric start.
- **Tables.** If Ω_graded is more than 10⁻⁵ from every existing anchor, the 8 k ≠ 0 tables take ~2 h (326 §5). A re-anchor adds another ~2 h plus 1–2 Newton steps.
- **Checks.**
  - def350: chunked, < 10 GB, minutes to tens of minutes.
  - resid340: serial arb evaluation over 4 elements, ~15–40 min.
  - jcheck: ≤ 3 h (capped).
- **Total: 1–3 h** if the anchor is reusable, **3–7 h** with a table build. One heavy job at a time.

## 2. Reading the graded test (decision rule)

- Take the interior-wake defect, r 45–190, by element: f = old (geometric, h up to ~60 at r ~ 200) / new (h = 10.8).
- Fit the effective h-order p_eff = ln f / ln(h_old/h_new), element by element at matching radius.
- The ratio h_old/h_new per element is known from the two layouts: the geometric widths at r 45–190 are ~15–50.
- p_eff then predicts every further h step: **gain(h → h′) = (h/h′)^p_eff**.

| graded result | action |
|---|---|
| all regions PASS (or within ×3) | run `final300.sh` as is |
| interior improved by ≥10² but still fails | h-limited: §3 option A (h = 7) |
| interior improved < ×10 | not h-limited: read the §3.0 diag before spending more DOFs |
| only the outer region fails, and resid340 says YES | edge-row artefact: option D, not resolution |

## 3. Contingency (ranked by cost per order of magnitude)

### 3.0 Diagnose first (free, part of step 5)

def350 already splits each element's B_sm by |m| shell and reports the bubble rate per degree and the last/max bubble energy. The script classifies each element:
- **ANGULAR** if the |m| > M (interior band edge) share is > 0.5;
- **RADIAL** if last/max > 10⁻⁶;
- **mixed** otherwise.

At M = 128 the coarse 350 runs had the band edge as a large part of B_sm (0.54 of 1.6). If ANGULAR dominates, options A and B buy nothing. Then only option C, or a shorter R, helps.

### A. Smaller h in the far zone (h ≈ 7): env only, zero code
- Setting: `GRADE=40,7 E=8` gives 8 + 38 = 46 elements, n ≈ 1.21 M (×1.44). Newton time is ~×1.5–2 and PC memory ~×1.44.
- **Check that this still fits the 55 GB cap** using the graded test's RSS. If RSS > 38 GB it does not fit; then use h = 8, which gives 41 elements and n ≈ 1.08 M.
- Gain = (10.8/7)^p_eff.
  - In the asymptotic regime p_eff → p + 1 ≈ 15, so the bound is ~10³ (optimistic).
  - With the measured p_eff from §2, use that instead.
- This is the cheapest lever **if** the graded test showed p_eff ≳ 5 (gain ≥ ×9).

### B. Raise p 14 → 18 in the far elements: needs ~30 lines of code
- **Is per-element p supported?** Yes in the core: `RadialBasis(elems, p)` takes a list of p (`gal_basis.py:67,84`).
  - It is **not exposed**: `gal_core.parse_size / make_basis / size_str` take a scalar p.
  - `prolong_gal`, `def350`, `gs_sup` and `trace232` rebuild the basis from the spec string.
  - So a spec token is needed (e.g. `Pr:q` = degree q on elements with r_a ≥ r), carried in size_str/meta, plus one regression (prolong, then jcheck at a small size).
- Gain from the measured p-decay of 0.5–0.8 per degree (natural log of bubble energy):
  - e^{4·0.5…4·0.8} = **×7–25** for +4 degrees;
  - **×20–120** for +6 (p = 20).
- To close the interior gap (~×6·10³ at the worst element) by p alone needs +11…+17 degrees (p ≈ 25–31). That is **not viable alone**.
- DOFs: far elements ×19/15, total n ≈ 1.0 M (+20%). Newton PC cost scales ~p² per element, so ~×1.4.
- Compared with A at equal DOFs: B gives ×7–25 for +20% n; A gives (1.54)^p_eff for +44% n. B wins only if p_eff < ~5 and the elements are RADIAL.

### C. Angular resolution (only if the diag says ANGULAR)
- M 128 → 192 makes n ×1.5. All 9 DtN tables must be rebuilt at the new M; arb cost grows ~M²–M³, so ~5–7 h. PC memory ×(1.5)² likely exceeds 55 GB with 32 elements.
- 350/351 call for M ≈ 450–600 at R = 300, which is **not feasible on this pod**.
- The realistic alternative is a **smaller R** (e.g. 150–200). It needs new tables and new 351 G_j, and the wake is shorter: ~half the far elements.

### D. Move the overlap or transparency (weaker tolerance on the far wake): no compute, no relief
- 351 §4 [PROVED form]: B_sm(x̄) is a Y₀^c (ledger Y1) quantity with allowance ~3.3·10⁻⁷ in Y_c units, the same order as the loop target.
- Moving S₂ to [3,6] plus the pressure-free form is **already counted** in the default targets (×25–×1600). No further formulation relief exists for the interior wake.
- The one real gap is the **edge element**. Y_c = V(D₂)′ is blind to a pure layer at r = R.
  - Computing the weak-form N-norm of the last element's residual (351 §6, owed, script-sized) could remove the boundary-layer part of the 0.52 from the budget.
  - That is the right fix if resid340 says YES and only the outer region fails. It is not a mesh change.

**Ranking:** diag (free) → D for the edge (script, no pod) → A (env only; size from the graded RSS) → B (code plus A-size run; combine A + B only if both RADIAL and p_eff is small) → C (smaller R; days).
