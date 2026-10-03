# ZONE_INTEGRATION — v93 merge of the two-zone angular split P1–P10 (2026-10-02)

## What was merged (live files; every touched live file backed up as `*.bak_v93`)
| piece | live file(s) | how |
|---|---|---|
| P1 | gal_zone.py (new) | as is. The P3 stub `gal_zone_stub.py` was NOT installed; gal_core imports `gal_zone` unconditionally |
| P2+P3+P9 | gal_core.py | 3-way merge (base = pre-merge live), textually clean |
| P2+P6 | gal_pc_par.py | 3-way merge; one conflict in `cache_key` (both hashed the zone): kept P6's `Z<r_d>:<M_in>:<M_out>` from `C.zone` |
| P4 | gal_fourier.py, gal_basis.py | as is |
| P5 | gal_jac.py, jcheck.py | as is |
| P6 | gal_pc.py, gal_pcmf.py | as is, plus the integration fix (d) |
| P7 | gal_bc.py | as is, plus fix (e). a313/a326/gal_bc_k1patch/gal_dtn_k1 were unchanged by P7 |
| P8 | gal_newton.py, gal_dns.py, gal_seed_{ff,hopf,spec}.py, final300.sh, run_gal.sh | as is, plus fixes (b), (c), (f) |
| P9 | ../a350/def350.py, ../a339/resid340.py, ../a232/trace232.py | as is (kern232 unchanged) |
| P10 | defect_dd.py, dd_bounds.py, dd_tables.py, gal_checks.py, ../b8_orbit.py | as is, plus fix (e) |

API.md has new sections ZONE P1–P10. P5's section was already there. The pre-merge originals are copied to `tests/zone_ref/` and serve as the
"off = identical" reference. The piece tests are copied to `tests/test_zone_P1..P10.py` and now point at the live tree. **All mocks were replaced**:
P5, P6, P8 and P10 used MockZone or attached `C.zone` to an existing Core; they now use real Z sizes (`Core(..., zone=ZoneLayout)`).
The P9 driver that stripped the Z token is gone, and def350 runs on a real zone checkpoint.

## Integration fixes
(a) `Z~r:M_in` is now accepted inside a size string (nearest node, like GAL_ZONE). It canonicalises to `Z<repr(node)>:M_in`.
    Spec §11 #7 and P8 use this form, and P2 previously rejected it with a float parse error.
(b) `prolong_gal` packed its output single-zone (`pack_x(c, Om)`). It now calls `pack_x(c, Om, dst)`, per the P3 note that callers must pass the size.
(c) `gal_newton.zone_tok` no longer parses partial meta dicts (KeyError 'p' broke the existing `test_cli_refuse_and_exit_codes`).
(d) `gal_pc.make_pc` defaults to mode `oseen` on a Z size when neither `mode=` nor GAL_PC_MODE is set. The coupled PC refuses a zone.
(e) `gal_checks.Checks.pack` and the `gal_bc.py` seed writer pass the size to `pack_x` (zone-masked).
    gal_core pack/unpack/x_len/residual use `getattr(C, "zone", None)` (stand-in cores in test_enrich_P8).
(f) **Krylov under a zone (P6 memory note).** gal_newton `--gmres-restart`/`--defl-k` now default to **60 / 10** for Z sizes and
    300 / 60 otherwise (`ZONE_GMRES_RESTART`, `ZONE_DEFL_K`). In gal_newton's own model, krylov_bytes = 8n(restart+13+4k). At x_len 2 464 905:
    the suggested 150/30 costs 5.6 GB, so the total is PC 50.47 + 5.6 + 2 ≈ **58 GB > 55 (does not fit)**. 60/10 costs 2.07 GB, so the total is ≈ 54.5 GB.
    P6's 54.05 GB uses its own lighter Krylov model 8·x_len·(restart+20). f32 refinement (`GAL_PC_REFINE`) is 0, i.e. off, by default.
(g) **Production r_d.** In final300.sh the documented default is now `ZONE=~61.67,192,400`. That is node 61.666… of G8:4.5:40:11:
    n_out = 264, size token `Z61.66666666666667:192`. The node 72.5 gives an inner defect of ≈4e-5 > 1.6e-5 at M_in = 192. Nothing is
    hard-wired: ZONE is still opt-in, so unset means single zone. The memory figures above are for 72.5. At 61.67, n_out goes 252 → 264 and x_len grows by about 0.4%.
(h) Test isolation: the P1 test leaked `GAL_R=300` into the environment, which broke `test_pc::test_oseen` later in the same session.
    The P2 test leaked `sys.modules['gal_core']`. Both are fixed.

## Test results (GAL_ZONE unset)
- Zone piece tests on the merged live code: P1 6, P2 82, P3 7, P4 5, P5 3, P6 5 (incl. production memory 54.05 GB: N_k 290 017, n_out 252,
  x_len 2 464 905), P7 3, P8 6, P9 4, P10 6. **All pass, 127 in total**, including the combined run with the existing suite (209 passed).
- Off-identity against the pre-merge originals is bitwise: size_str / cache key (P2), Core residual (P3), jac_action and blocks (P5), OseenPC
  f64/f32 apply (P6), boundary rows (P7), def350/trace232/resid340/diagnostics outputs (P9), and dd residual and table key (P10).
- Existing suite, all rc=0 / pass: test_basis, test_bc 53/53, test_core, test_gal_bc_0F 24/24, test_defect_dd_0F 22/22,
  test_dd_bounds_R 15/15, test_newton 16, test_jac, test_enrich, test_seed_spec, test_fourier, test_pcmf, test_pc, test_defect_dd,
  test_manufactured, test_seed_ff, test_defect_dd_k0arb, test_dns, test_enrich_P1..P10, test_enrich_integration.
  test_pc_speed reports "worst PC diff 0.00e+00".
- Zone-on: P5 FD (k = 0, 1, K and band M_in) ≤ 1e-8; P6 zone GMRES 26 its against 30 for the single zone (f64). f32 converges.

## End-to-end tiny case (zone on)
Seed: `/tmp/claude-0/sd/r300.npz`, a converged single-zone orbit `12,6,24,2` at R = 300 and Re = 65 (|R| 5.8e-11).
Layout: `GAL_ZONE=~10.79,12,24` gives `12,6,24,2,Z10.785728585364833:12` (5 inner and 7 outer elements, n_out 28, x_len 4719 vs 5979).
- prolong_gal zone cut: rel 2.98e-2 (WARN). This M=24 orbit carries real content above m=12 near the cylinder. At r_d = 17.35 the cut is 13%.
- Newton (oseen PC, restart 60/defl 10 by default) |R| went 13.8 → 1.48 → 3.9e-1 → 3.2e-2 → 1.3e-3 → 2.8e-6 → **4.8e-11** in 6 steps,
  quadratic over the last three. Log: /tmp/claude-0/e2e/z300.log, checkpoint /tmp/claude-0/e2e/z300.npz.
- `jcheck.py` with the zone on: Omega 2.5e-13, random fields ≤ 9e-15, residual direction 5.5e-15. The zone band k = 0/1/2 directions across M_in
  give ≤ 3.9e-15 at h = 1e-4, ≤ 4e-13 at h = 1e-6, and ≤ 2.3e-9 at h = 1e-8 (roundoff). **That meets ≤ 1e-8.** Log: /tmp/claude-0/e2e/jcheck.log.
- zone→single→zone round trip is bitwise exact (zcut 0). def350 runs on the zone orbit and prints zone/zgap/zclamp. On this
  coarse tiny size its in-band strong-residual number (1.2e1) is larger than the single-zone M=24 run (1.5): the inner modes 13–24 were cut. The
  (E) term is nan for this size with the zone on or off, which is pre-existing.

## Not done / open
- §11 #7 exactly as specified (`6,10,24,2,G40:15,Z~60:12` seeded from a single-zone M=12 orbit): no such orbit exists locally. The test
  (`tests/test_zone_P8.py::test_tiny_orbit_quadratic`) skips unless `ZONE_P8_SEED=` is set. The e2e above is the substitute.
- §11 #8: the outer-zone band-edge drop ≥ 10× against the single zone at M = M_in needs a converged single-zone M_in orbit. Not run.
- P7 production tables (M_out = 400): estimated ≈ 3.2 h wall on 14 procs, not built. P9's def350 at production decides r_d (61.67 recommended).
- The production memory (54 GB) is a model, not a measurement.
