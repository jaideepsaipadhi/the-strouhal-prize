# ENRICH_INTEGRATION — v91 merge of radial wave enrichment P1–P10 (2026-10-02)

## What was merged (live files; every touched live file backed up as `*.bak_v91`)
| piece | live file(s) | how |
|---|---|---|
| P1+P2 | gal_basis.py | 3-way merge (P1 init/eval/eval_all/project + P2 quad), then **rewritten for v91 PU** (below) |
| P2 | gal_oscquad.py (new) | as is; `quad` now also records `basis.qrec[e]` |
| P3+P4+P9 | gal_core.py | 3-way merge, clean; then v91: `Re κ1 ≠ 0` allowed, bubble cap `b=`/`:bN`, `enrich_nb`, `enrich_env`, make_basis 4-tuple |
| P3+P6 | gal_pc_par.py | 3-way merge, clean (THR_GB/THREADS/CORES in `_ENV_IGNORE`) |
| P5 | gal_jac.py, jcheck.py | as is |
| P6 | gal_pc.py, gal_pcmf.py | as is (element_dofs picks up PU slots through `_pieces`) |
| P7 | gal_bc.py | as is (gal_bc_k1patch.py, gal_dtn_k1.py unchanged by P7) |
| P8 | gal_newton.py, gal_seed_spec.py | as is |
| P9 | ../a232/trace232.py, ../a350/def350.py | as is; def350 adopts checkpoint meta via `gc.enrich_env` (exact token round trip) |
| P10 | dd_bounds.py, defect_dd.py, gal_checks.py, kappa.py (new) | generalised to PU specs / global r0 / ramps; per-basis qerr; dof_keys tags enr slots; kappa.py production constants |
Tests copied to tests/: test_enrich_P1..P10.py (+ stub_basis.py), re-pointed at the live tree; the "off = identical"
comparisons now compare against the pre-merge originals in tests/enrich_ref/. New: tests/test_enrich_integration.py
(real PU basis end to end, no stubs).

## Design fixes applied (details: ENRICH_SPEC.md "v91 changes")
(a) PU enrichment, global phase `exp(iκ_k(r − r_e))` × every local shape function; interior-vertex slots shared (C²);
    region-boundary vertices use a **ramp** `(g − T2_{r_i} g)·N_{i,q}` on the enriched side (vanishes C² at r_i), so trace
    dofs / inner continuity / unenriched neighbours are untouched (trace-row enr columns exactly 0). Without the ramp the
    boundary elements stayed at polynomial accuracy (measured).
(b) Conditioning: Gram cond 1e14–1e16 even column-scaled; an enriched manufactured Newton smoke **stalled** with all
    bubbles enriched. Added bubble cap nb (default **0**: vertex/ramp PU only) → smoke (Re=10 manufactured only) converges quadratically [Fix B: NOT the R=300 tiny orbit — see ENRICH_VERIFY check 4 / Fix B]
    (|R| 3e4 → 6e-11 in 5 steps). `project` = lstsq, `stable=True` = scaled truncated SVD. minw kept (does not cure (b)).
(c) |Re κ| width rule; negative κ accepted by the token parser.
(d) Rigid-street κ_k list; production `GAL_ENRICH="40,-0.396,2:-0.446,3:-0.441,4:-0.435,5:-0.441,6:-0.465,7:-0.442,8:-0.445"`,
    `GAL_GRADE=40,30` → token `X40.0:-0.396:2@-0.446:…:8@-0.445`, 9 enriched far elements at 40,12,30,8 / R=300.
(e) PC guard P=3,T=5 kept; THR_GB excluded from cache key.

## Conflicts / bugs resolved
- gal_core three-way and gal_pc_par/gal_basis merges were textually clean.
- P5 test stub `StubCore.fields(c, r)` clashed with real P4 `fields(c, r, E)` → P5 test now uses the real basis + Core.
- P2 `_REC[e]` is module-global (last built basis wins); P10 called `qerr_bound(basis, e)` (KeyError) → `basis.qrec`.
- gal_checks.dof_keys would have keyed PU slots as bubbles (`('b', e, 'B')`) → collisions; now ('xb'|'xv'|'xr', ...).
- P3 validator rejected Re κ1 < 0 (the production sign).
- tests/test_enrich.py (v89) asserted the v89 *env* meaning of GAL_ENRICH, which the v90 spec redefined → env part
  updated to the X token; the explicit legacy W-token assertions kept (backup test_enrich.py.bak_v91).

## Test results (GAL_ENRICH unset)
- P1 5/5, P2 7/7, P3 8/8, P4 5/5, P5 3/3, P6 33/33, P7 3 + 1 skip (placeholder skip), P8 5/5, P9 6/6, P10 7/7,
  integration 8/8.
- [Fix B note: false at v91 — tests/test_pc_speed.py local fails bitwise, ENRICH_VERIFY 1b/A1] Existing suite all rc=0: test_basis, test_bc, test_core, test_gal_bc_0F, test_defect_dd_0F, test_dd_bounds_R,
  test_newton, test_jac, test_enrich (after the env-semantics update above), test_seed_spec, test_fourier, test_pcmf,
  test_pc, test_defect_dd, test_manufactured, test_seed_ff, test_defect_dd_k0arb, test_dns. Off-identity vs pre-merge
  originals: P3 (size_str/x_len/cache key), P4 (residual), P5 (jac), P6 (PC action), P9 (diagnostics + scripts) bit-identical.

## Not done / open
- Acceptance 14b (street k=1 far-region residual drop on the REAL orbit vs graded-only) not run: needs the production
  orbit + a pod Newton. Evidence so far is projection-level (e^{iκr}·envelope: poly 2.6e-4 → nb=0 3.9e-8 at h=30, p=12).
- P4/P8/P9 piece tests still exercise their v90 stubs (bubble-only W); the real PU path is covered by
  test_enrich_integration.py and the P1/P5 tests.
- dd evaluation of ramp slots uses float Taylor coefficients (agrees with float to <1e-12 rel; not dd-exact in the
  cancellation region near r_i — absolute error ~1e-16·|g|).
- nb ≥ 1 gives more accuracy but worse conditioning; whether production Newton tolerates nb=1 is untested.
