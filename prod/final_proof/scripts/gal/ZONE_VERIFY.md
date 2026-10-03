# ZONE_VERIFY — adversarial verification of the v93 two-zone merge (2026-10-02)

Machine: 2 cores, 7.8 GB. Scratch with all logs and inputs: `/tmp/claude-0/zv/`. I did not reuse the integrator's artefacts. Seeds were built fresh.

| # | check | verdict |
|---|---|---|
| 1 | full suite + zone tests, GAL_ZONE unset; off ⇒ bit-identical to `*.bak_v93` | **PASS** |
| 2 | zone on (R=300, r_d node): jcheck, symmetry, vanishing at r_d, trace rows | **PASS** |
| 3 | spec #7: single-zone M=12 seed → two-zone Newton converges quadratically | **PASS** (driver); the test in the repo **FAILS on its timeout** (A3) |
| 4 | spec #8: outer-zone band edge drops ≥10× vs single zone at M=M_in | **FAIL** in aggregate (1.6×); ≥11× only on the 4 elements next to r_d |
| 5 | production memory (r_d≈61.67, f32, Krylov 60/10) ≤ 55 GB | **FAIL**: 55.18 GB (CLI model), 55.85 GB (gal_newton's Krylov model) |
| 6 | DtN tables builder at small M_out; estimate for M=400 | **PASS** (the builder works); the estimate is optimistic (A2) |
| 7 | seed round trip exact; checkpoint zone mismatch refused; DNS refused | **PASS** |
| 8 | final300.sh accepts ZONE and runs its checks (tiny) | **FAIL**: jcheck and resid340 break under ZONE (B1, B2) |

## Evidence
**1.** I ran every `tests/test_*.py` on its own (pytest for pytest files, `python3` for the script-style ones): **40/40 rc=0**, including zone P1–P10. The one skip is in test_enrich_P7. `test_pc_speed.py` passes as a script ("worst PC diff 0.00e+00"). Note that a single `pytest tests/` run hits an INTERNALERROR because the script-style files `sys.exit` at import. That is pre-existing.
Off-identity: I built a tree from every `*.bak_v93` (21 files, `gal_zone.py` removed) and computed SHA1 hashes of size_str, residual, `jac_action` and the OseenPC apply on `4,6,8,2` (random x) and on `6,10,12,2,G40:15` (converged orbit), plus the coupled PC apply on `4,6,8,2`. All hashes are **identical** (`/tmp/claude-0/zv/off_*.txt`).

**2.** Size `6,10,24,2,G40:15,Z54.444…:12` at R=300, on my converged zone orbit (n=193, n_out=136, x_len 20127). Script: `zchk.py`.
- Zone residual vs the single-zone M=24 residual restricted to `act`: 3.0e-16 rel (random c).
- P_S defect of R: 2.3e-16. Reality defect: 7e-21. Inactive c and R are exactly 0.
- Outer-only modes |m|>12: ψ, ψ′, ψ″ at r_d are 0, 1.4e-18 and 2.0e-19, and ψ ≡ 0 on [1, r_d]. ψ‴ is nonzero (6.9e-4), as expected for a C² space.
- gal_bc boundary hook before masking: it touches 443 entries, all at trace dofs j∈{70,71}. **None** of them is inactive.
- My own central-difference FD, independent of jcheck.py, at h=1e-4 and 1e-6:

  | direction | rel. error |
  |---|---|
  | random | 1.3e-14 |
  | **Ω** | 3.4e-12 / 3.5e-10 |
  | all outer-only | ≤1.4e-14 |
  | band m∈[11,14] | ≤1.9e-14 |
  | m=M_out | ≤4.9e-14 |
  | k=0/1/2 outer-only | ≤1.0e-13 |

  Everything is ≤1e-8.

**3.** Seed: a fresh single-zone `6,10,12,2,G40:15` orbit at R=300 (|R| 4.3e-11, `s12.npz`). `Z~60:12` resolves to node 54.44, which is correct: it is the nearest node (68.89 is the other neighbour). zcut = 0.
History: 1.16 → 1.39e-1 → 4.97e-2 → 5.87e-3 → 1.90e-4 → 1.63e-7 → **4.92e-11**. This satisfies the P8 test's criterion over the last 3 steps.
`ZONE_P8_SEED=… pytest test_zone_P8 -k tiny` **fails with TimeoutExpired**: the 300 s subprocess limit runs out on 2 cores, and the run needs ≈5 min.

**4.** def350 Hardy per-element shells, extracted via runpy:
- zone orbit: M_e=12 inner, 24 outer, edge band M_e<|m|≤2M_e
- single-zone M=12 (`s12`): edge band 12<|m|≤24
- single-zone M=24 (`s24.npz`, converged 4.9e-11): edge band 24<|m|≤48

Outer elements, band-edge norm:

| element [ra, rb] | zone | single M=12 | drop | single M=24 |
|---|---|---|---|---|
| e7 [54,69] | 1.27e-2 | 1.96e-1 | **15.4×** | 1.23e-1 |
| e8 [69,83] | 1.36e-2 | 1.98e-1 | **14.5×** | 1.35e-1 |
| e9 [83,98] | 1.47e-2 | 1.94e-1 | **13.2×** | 1.37e-1 |
| e10 [98,112] | 1.60e-2 | 1.81e-1 | **11.4×** | 1.36e-1 |
| e11 | 6.2e-2 | 1.74e-1 | 2.8× | |
| e12 | 1.02e-1 | 1.64e-1 | 1.6× | |
| e13 | 1.27e-1 | 1.53e-1 | 1.2× | |
| e14–e20 | 1.17–1.36e-1 | 1.17–1.42e-1 | ≈1.0× | 1.01–1.21e-1 |
| e21 | 1.19e-1 | 1.41e-1 | 1.2× | |
| e22 | 1.43e-1 | 2.16e-1 | 1.5× | |
| e23 | 2.84e-1 | 5.27e-1 | 1.9× | 2.64e-1 |

**Outer total: zone 5.12e-1 vs 8.28e-1, a drop of only 1.6×.**

Other def350 outputs: inner elements agree to 1.0–1.1×; zgap 0.425 (equal to the inner edge, because M_out = 2M_in); zclamp 7.1e-2 (rel 5.9e-2); B_quad_diff 6e-15.

Diagnosis: on the far elements the zone result ≈ the true single-zone M=24 result. So the far wake at R=300 is not resolved by M_out=24 in either discretisation. This is **not a zone-code error**: §11 #8's ≥10× is unattainable on any tiny case where the outer zone carries wake content. The 10× seen at e7–e10 is partly because the zone orbit's near wake is smoother: its inner region was truncated at 12, and Ω differs (zone 0.4924 vs 0.4736 for single M=24).

**5.** Command:
```
GAL_R=300 GAL_GRADE=8,4.5,40,11 python3 gal_pc.py memory '8,14,400,8,L0,G8:4.5:40:11,Z~61.67:192' 1 --mode oseen --dtype f32 --restart 60 --cap 55
```
Output: n_out=264, N_k=295009, x_len=2507337.
- pc: lu 49.1 + wood 1.88 + asm 0.27 + work 0.34 = 51.58 GB
- plus krylov 1.60 and parent 2.0 = **55.18 GB > 55, rc=4**
- With gal_newton's own Krylov model 8n(60+13+40) = 2.27 GB, the total is **55.85 GB**.

The integrator's 54.05 / 54.5 GB figures were for r_d=72.5, not the recommended 61.67.

**6.** `gal_bc.py tables --M 10 --K 1` built and wrote the k=0 and k=1 tables (I deleted them afterwards).
- Dry estimate for M=400 from the spec's M=128 measurement (`--t-meas 1184 --measure-M 128`): 44.7 core-h, "3.2 h wall on 14 procs".
- The same estimate from a fresh M=16 measurement (20.6 s): 14.3 core-h / 1.0 h.

The wall figure is core-h/procs. The builds run sequentially with `--procs` each, so this assumes perfect 14-way strong scaling and underestimates the wall time. Spec §5 says 4–6 h. A plain `--dry` measures M=200 first, which takes >10 min on 2 cores.

**7.**
- zone→single→zone: bitwise (max|diff| 0, zcut 0).
- single12→zone→single12: bitwise.
- zone→zone (r_d 54.4→68.9): cuts with a WARN at rel 6.5e-2, as specified.
- `check_meta` with another zone raises ValueError. `--resume` with `Z~70` exits **6** ("zone mismatch … refuse to resume").
- gal_dns exits 6 with GAL_ZONE set, and also with a Z token in `--layout`.

**8.** Command:
```
W=… SEED=s12 GRADE=40,15 E=6 P=10 M=24 K=2 ZONE='~60,12,24'
```
- `ZONE='~60,12,30'` exits 6 (M_out ≠ M), which is correct.
- The real script fails at Newton with **exit 127**: `/usr/bin/time` is absent on this host. That is pre-existing.
- I re-ran a scratch copy with the `time` prefix stripped (`f300_local.sh`):
  - tables built; Newton PASS (|R| 9.8e-12, zone token, GAL_ZONE passed)
  - def350 ran (zone lines present; region FAIL is expected at this size)
  - **resid340 FAIL**: `gs_sup: len(x) 20127 != 23547 for size …,Z54.44:12`
  - **jcheck FAIL(no output)**: `unpack_x: len(x)=20127 but size 6,10,24,2,G40:15 needs 23547` (run without GAL_ZONE)
- The regression step also FAILs (`GAL_DTN_KNZ=arb needs GAL_DTN_KNZ_OMEGA` in test_bc, because the env is exported before step 0). This is pre-existing and unrelated to the zone (the diff against `.bak_v93` touches only ZONE lines).

## Defects — two independent groups (disjoint files)
### Group A — gal_pc.py, gal_newton.py, gal_bc.py, tests/test_zone_P6.py, tests/test_zone_P8.py
- **A1 (blocking, #5).** Production at r_d=61.67 does not fit in 55 GB: 55.18 GB by the P6 model, 55.85 GB by gal_newton's model. Options:
  - cut the Krylov space (P6 model: restart ≤ 50; gal_newton model with defl 10: restart ≤ 17, so reduce defl as well), or
  - drop the parent allowance, or
  - change r_d / M_in.

  Also unify the two Krylov models (P6 `8x(r+20)` vs gal_newton `8x(r+13+4k)`). test_zone_P6 asserts only the 72.5 case: add 61.67.
- **A2 (#6).** `tables_cli` reports wall = core-s/procs while it builds sequentially at `--procs` each. Report a realistic wall time (spec: 4–6 h), and let `--dry` skip the M=200 measurement when a cached measurement exists.
- **A3 (#7).** `test_zone_P8::test_tiny_orbit_quadratic` has a 300 s subprocess timeout that is too short (≈5 min on 2 cores). Raise it or make it configurable. The test also needs a seed. Recipe: Newton from `/tmp/claude-0/sd/r300.npz` to `6,10,12,2,G40:15` (done here: `/tmp/claude-0/zv/s12.npz`).

### Group B — final300.sh, ../gs_sup.py (via ../a339/resid340.py), ../a350/def350.py, ZONE_SPEC.md
- **B1 (blocking, #8).** final300.sh step 7 runs `jcheck.py $OUT $SIZE` without `GAL_ZONE=$ZONE`, which gives a length mismatch. Pass the zone, or pass `zone_env` of the checkpoint meta, and fix the header comment ("newton and def350 ONLY").
- **B2 (blocking, #8).** resid340 calls `../gs_sup.py`, which computes `nx = fixS_dim·n+1` and unpacks single-zone. Use `gc.x_len`/`gc.unpack_x`, and run it with the zone (final300 step 6 likewise).
- **B3 (#4).** §11 #8's ≥10× cannot be met on a tiny R=300 case with outer wake content: the far elements are limited by M_out itself. Restate the criterion as "outer elements match single-zone M_out within X" plus "≥10× on elements where M_out resolves". Have def350 export the per-element band edge in `per_element` (today it is only in the aggregate).
- **B4 (pre-existing, env).** final300.sh hard-requires `/usr/bin/time`, and step 0 runs test_bc with `GAL_DTN_KNZ=arb` exported but no `GAL_DTN_KNZ_OMEGA`, so it always reports regress FAIL.

## Fix B (2026-10-02) — final300.sh, ../gs_sup.py, ../a350/def350.py (+ new ../a350/zone8_def350.py), ZONE_SPEC.md
Backups `*.bak_fixB`. Scratch `/tmp/claude-0/fixB/`, dry-run logs `/tmp/claude-0/f300dry*`.
- **B2.** gs_sup uses `gc.x_len`/`gc.unpack_x` on the meta size (the Z token comes from the meta). resid340/trace232 now load zone orbits and print the per-element M_e.
- **B1 / zone-awareness.** After Newton, final300 reads the checkpoint's own size and `gc.zone_env(size)` (OSIZE/OZONE). def350, resid340 and jcheck all run with `GAL_ZONE=$OZONE`; jcheck also gets `$OSIZE` and `GAL_DTN_KNZ_OMEGA`. There are guards: if ZONE was requested but the checkpoint is single-zone, newton is FAIL. If the zone lines are missing from the def350 or resid340 log, the step is FAIL. Header comment corrected.
- **B4.** `/usr/bin/time` is now optional. Step 0 runs test_bc with DtN off and GAL_GRADE empty, so it no longer always FAILs. `--memcap` and `GAL_PC_CAP_GB` are parameters (MEMCAP, PC_CAP).
- **Other defects fixed:**
  - Step 4 re-anchor now reuses a cached complete k-table set within 1e-5 (`pick_anchor`). Before this, it rebuilt the tables every time.
  - The def350 diag used `m_shell[-1]` (|m|>M), which is wrong for inner zone elements. It now uses the per-element `B_edge` over M_e<|m|≤2M_e.
  - resid340 used to PASS when the smooth fit was NaN (NEL=2 window too short). That case is now FAIL.
- **DRY=1 mode.** Tiny end-to-end run: `6,10,24,2`, G40,15, `ZONE=~60,12,24`, seed s12, 2 procs, NEL=4. In DRY mode, def350 and resid340 only have to *run* zone-aware; their physics verdicts at tiny M are not gated. Result: **OVERALL PASS**.
  - regress PASS; newton PASS |R| 9.7e-12 (re-anchor + re-polish exercised); def350 ran (zone lines present).
  - resid340 ran zone-aware; its boundary-layer verdict is YES, which is physics at M=24.
  - jcheck PASS 5.8e-13 over 10 dirs (zone band included).
  - Two earlier runs were killed by SIGTERM because of shared-host contention or a tool timeout, not a script error. Newton resumed cleanly.
- **B3 / spec #8 v2.** def350 now exports `M_e` and `B_edge` in `per_element`. `a350/zone8_def350.py` judges three def350 jsons (zone, single M_in, single M_out):
  - (A) consistency. Inner: zone/s(M_in) ∈ [2/3, 3/2]. Outer: zone ≤ 1.5·s(M_out).
  - (B) on outer elements where M_out resolves (s(M_out) edge/B_sm ≤ 0.1): gain vs M_in ≥ 10×. If no such element exists, B is N/A.

  Tiny result (DtN off, z/s12/s24): **A PASS** (inner 0.93–1.00, outer ≤ 1.19). **B N/A**: single M=24 has edge/B_sm ≈ 0.5–1.0 on every outer element, so the wake is not resolved there. Aggregate 1.6× (reported only). Production must show B non-empty.
- **Side finding (not fixed, group A/verifier).** s24.npz has Ω=0.4736, while z has 0.4924 and s12 has 0.4997. That orbit is likely a different branch or not the M_out reference. This explains the odd z/s24 = 0.10 at e7–e10. Rebuild s24 from z (zone→single embedding) before using it as the reference.

## Fix A (group A: gal_pc.py, gal_newton.py, gal_bc.py, tests/test_zone_P6.py, tests/test_zone_P8.py; backups `*.bak_fixA`)
- **A1 fixed.** Production `8,14,400,8,L0,G8:4.5:40:11,Z~61.67:192` f32 bm=1, cap 55:
  `pc 49.76 (lu 49.1 + wood 0.07 + asm 0.27 + work 0.34) + krylov(40, defl 2) 1.22 + parent 2.0 = 52.98 GB` (rc 0, margin 2.02 GB).
  - Zone Woodbury is now **implicit** by default (`GAL_PC_ZWOOD=implicit`): Z = B⁻¹PU (1.88 GB) is no longer stored. Apply computes y = w − B⁻¹(PU s), s = (I+VZ)⁻¹Vw. Z exists only transiently, one k at a time, during the build. Cost: one extra LU solve per k per PC apply. Accuracy: implicit vs stored is 1.4e-14 (f64) and 9.5e-6 (f32, the rounding of the stored Z). `GAL_PC_ZWOOD=stored` restores the old path. The GAL_PC_PROCS/CACHE/THREADS path (gal_pc_par is not a group-A file) still stores Z and warns that the 55 GB budget assumes the sequential path.
  - **One Krylov model**: `gal_pc.zone_krylov_bytes == gal_newton.krylov_bytes = 8n(restart+13+4k)`. Zone defaults are now 40/2 in both files (were 60/10 and 60). The CLI takes `--restart` and `--defl`. The old configuration, `GAL_PC_ZWOOD=stored --restart 60 --defl 10`, still gives 55.84 GB, which reproduces the verifier's figure.
  - Caveat: GMRES(40) on the tiny case needed 71–114 its per Newton step (restarts). Production iteration counts at restart 40 are unmeasured.
  - test_zone_P6: new tests `test_memory_cli_production_6167` (≤53 GB, unified model) and `test_zone_wood_implicit_equals_stored`. The threads-bitwise reference is now the stored mode. The f32 test checks iwood.
- **A2 fixed.** `tables_cli` now reports wall = core-s/(procs·eff), with the range eff 0.8..0.5 or `--par-eff`. The spec case gives 44.7 core-h → **4.0–6.4 h** on 14 procs. The k=0 measurement is cached in `_dtncache/tables_measure.json`, so `--dry` reuses it; `--remeasure` forces a new one.
- **A3 fixed.** The tiny orbit test is now `6,10,16,2,G40:15,Z~60:12` with GAL_ZONE `~60,12,16`, seeded from s12. zcut is exactly 0 and asserted. tol is 1e-8. Seed: `ZONE_P8_SEED`, else `/tmp/claude-0/zv/s12.npz`. Timeout: `ZONE_P8_TIMEOUT`, default 1200 s. Observed |R| sequence: 0.886 → 9.5e-2 → 3.2e-3 → 2.7e-5 → 4.7e-9, which is quadratic. Run time: **3m18s, 6 passed**.
- Reruns:
  - pass: zone P1–P8 and P10, test_pc 8, test_newton 16, test_pcmf 5, test_jac 6, test_bc 53/53.
  - **test_zone_P9::test_off_def350 FAILS** (a.json ≠ b.json at r100). def350 is group B and was being edited concurrently; this failure is not from group-A files.

## Final test (2026-10-02) — pre-hand-off; backups `*.bak_final`; scratch `/tmp/claude-0/final/`
| # | check | verdict |
|---|---|---|
| 1 | full suite (40 files) + P9 `test_off_def350` | **PASS** 40/40 (after the fixes below, rerun) |
| 2 | GAL_ZONE unset ⇒ bitwise vs a tree built from all 21 `*.bak_v93` (size_str, R, J, oseen PC, coupled PC; `4,6,8,2` random, `6,10,12,2,G40:15` orbit, R=300) | **PASS** (identical SHA1, `off_*.txt`) |
| 3 | `DRY=1 final300.sh` with ZONE on | **PASS** (OVERALL PASS, `ZONE8=full` and `=proxy`) |
| 4 | single→two-zone Newton | **PASS**: 1.16 → 1.8e-1 → 7.0e-3 → 2.3e-5 → 1.1e-8 → 4.9e-11 (f32 + k0 f64); test_zone_P8 tiny quadratic; jcheck worst 6.1e-13 (10 dirs, zone band k=0,1,2 ≤ 2e-15 at h=1e-4) |
| 5 | s24 oddity; spec #8 band-edge gain | s24 is **not** another branch (below); #8 **demonstrated** at R=100: B PASS 15.6×/10.6× |
| 6 | production memory ≤ 55 GB | **FAIL as specified**: 56.62 GB once the f32 defect is fixed (below); 61.67/176 = 54.27 GB fits |

- **P9 test_off_def350.** def350 is right: Fix B deliberately adds `per_element.M_e` / `B_edge` also with the zone off (the zone8 judge reads them
  from single-zone jsons). The test now requires stdout identical, json identical after removing exactly those two keys, and M_e == M.
- **s24.** An independent Newton from s12 (M=12) straight to single-zone `6,10,24,2,G40:15` lands on Ω = 0.4736291290, the same as s24 to 10 digits.
  The spread is angular under-resolution, not branching: M=12 has Ω 0.4997 / Cd 1.72, M=24 has 0.4736 / 1.51, and R=100 shows the same picture (M=12 0.4738, M=24 0.4560).
  The zone orbit (inner 12) sits near M=12 (0.4924) because the cylinder region dominates. s24 is the consistent M_out reference, so it is kept.
- **Spec #8 (judge change).** Inner (A) is now one-sided, zone/s(M_in) ≤ 1.5. The zone is legitimately *better* inside r_d (R=100: 0.53–0.80) because the outer M_out
  corrects the global orbit. R=100, `8,6,24,2,Z~10.04:12`, with all three orbits converged in one env: A PASS, B PASS on e4/e5 (15.6×, 10.6×), aggregate 2.1×.
  Production cannot run single M_out=400 or M_in=192. So final300 step 8 judges `ZONE ZMIN ZONE --res=0.05`, which selects the same e4/e5 at R=100.
  `ZONE8=proxy` (production default) uses the truncated zone orbit. It is a lower bound (11.0×/7.2×) and is reported, not gated. `ZONE8=full` is a gated child run. It is DRY-only by default.
- **Blocking defect found: all-f32 zone PC diverges with exact DtN.** k=0 solve error 1.18 vs f64, while k≥1 is 5e-4. The tiny Newton stalls at it 1 (GMRES rel 1.4–3.5).
  The same happens single-zone (rel 0.60), so the problem was latent before the zone. Cause: the equilibrated k=0 block without its low-rank closure has a near-null
  m=0 mode, the ψ₀ q=0 dofs (B⁻¹ growth 1.6e10), and the Woodbury capacitance has cond 6e11. Pinning the dof did not help (capacitance 1e13).
  **Fix:** under f32, the zone k=0 is factorised in complex128 (`GAL_PC_K0_F64=1`, default). PC error vs f64 is 4e-3, and Newton matches f64 step for step. The f64 and off paths are unchanged.
  Cost: production 61.67/192 is **56.62 GB**. Options are cap 58 on the 71 GB cgroup, or `Z~61.67:176` = 54.27 GB. 72.5/192 = 55.44 GB.
- final300: with ZONE, `GAL_PC_DTYPE=f32` and `GAL_PC_PROCS=1` are now forced. Before this, the defaults f64 / PCP=9 would have aborted the production PC build.
  The jcheck gate is now 1e-8 (spec #4). Step 8 / `zone8` is added. `NEWTON_ARGS` is passed through. DRY uses PCP=1 like production.
- gal_newton `--help` text now gives the Fix A Krylov defaults (40/2). test_zone_P6 has a new test, `test_memory_cli_mixed_k0_f64`. The legacy all-f32 checks pin `GAL_PC_K0_F64=0`.

## v94 hand-off (2026-10-02); backups `*.bak_v94`
| # | item | verdict |
|---|---|---|
| 1 | P9 `test_off_def350`, strict byte-identical json (as in `.bak_final`) | **PASS** (5/5 P9, incl. new `test_off_def350_edge`) |
| 2 | GAL_ZONE unset vs `*.bak_v93` tree, `8,6,32,2` R=300 Re=65 DTN, random x | **PASS**: R and J·v SHA1 identical |
| 2b | jcheck `8,6,32,2` off / `…,Z17.35:16` on | **PASS**: best-h worst 3.2e-12 off / 2.1e-12 on (Ω dir); fields ≤1.5e-14; zone band k=0..2 ≤5.5e-15 |
| 3 | `DRY=1 final300.sh`, zone on, ZONE8=full, JCHECK=1 | **PASS** (jcheck 6.1e-13, zone8 15.4×) |
| 4 | s24 | dropped: no test references it. Like-for-like is now `zone8_demo.sh`, which builds all orbits along one continuation chain and checks the branch (Ω of single M_out rebuilt from z = the original, 6e-14) |
| 5 | band-edge drop ≥10× | **PASS on the resolved outer elements** (15.6×, 10.6×); the aggregate is 2.1×; auto-reported by `zone8_demo.sh` |
| 6 | production memory ≤55 GB at 61.67/192 f32 | **FAIL**: 56.62 GB (k0 complex128 required). 176 → 54.27 GB |

**Root cause of the P9 failure.** Fix B made `def350.py` *always* write `per_element.M_e` / `B_edge`, including for single-zone orbits, so the json of the off path stopped being byte-identical to v93. The earlier `bak_final` patch relaxed the test to pop those keys.

v94 fix: def350 writes them only when the zone is on or `--edge` is given. final300 passes `--edge` to both def350 calls whose json feeds zone8_def350 (step 5 and the step-8 proxy truncation; the ZONE8=full child inherits step 5). The test is back to the strict byte comparison. A new test pins the `--edge` superset.

Note: at M=32 `gal_bc` uses the DtN symbol (auto threshold 350), so item 2 does not exercise the exact tables.
