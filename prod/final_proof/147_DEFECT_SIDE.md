# 147 — B12 certified defect (ssrc, QF split, velocity form, Ozaki path), p29 upper-print fix, pod side bundle

Round v27. Owned files: `scripts/gal/{defect_dd,dd_bounds,dd_tables}.py`, `scripts/defect_cert.py` (unchanged), `scripts/gal/tests/test_defect_dd.py`, `scripts/p29fix_*.py`, `side/`.

## Status

| item | status | evidence |
|---|---|---|
| B12a ssrc (Oseen wake source) booked rigorously | **CLOSED** | §2. The certified map now uses the arb-enclosed s_m (`dd_tables.ssrc_arb`, radius ≤ 2e-39, rounded to dd with the radius booked). Float scipy ssrc is kept only for float-sync tests. Tests `t_ssrc` (3 PASS). |
| B12b QF/(I−Q)F split | **REDUCED** (decision made) | §3.1. The float Gram split (`defect_cert.phys_split_IND`) is **not used**: Y_S takes the certified rows directly and Y_T takes the full ‖F‖. Missing input: a certified *full* ‖F(x̄)‖ in ℓ²(w)L², which rows cannot give. |
| B12c velocity-form D rows (no P̃) + π-invariance test | **CLOSED** (residual side) | §3.3, `t_velocity_form` (2 PASS). The Jacobian half (P̃-free A_D) stays with assembly. |
| B12d chunked Ozaki path ≤ 15 GB / ≤ 32 cores | **CLOSED** (code + tests) | §3.2. Error-free slice GEMM with the error charged in `runtime_bound`, a q-chunked dd FFT, a GEMM-temporary cap, and memory O(slices·rows·n). `t_ozaki` 3 PASS. S2 memory model < 6 GB. |
| B12e certified defect on pol_k16, bound vs float residual | **OPEN (not run to completion)** | §3.4. The sandbox has 2 cores at load 19–27 and < 2 GB free. Run 1 was OOM-killed, which exposed a 0.5 GB Ozaki temporary, now capped. Run 2 hit the 10-min cap inside the dd residual (peak 0.64 GB). Moved to pod stage C0. |
| r = 100 closure rows in the final F | **REDUCED** | §3.5 |
| p29 print `.upper()` with outward rounding | **CLOSED** (code) | §4. Selftest PASS, sandbox diag/rerun/merge dry run PASS. The masses stay REDUCED until the pod rerun and merge (stage A). |
| side bundle + runbook, one nohup launch | **CLOSED** (ready) | §5. `cert/side_bundle.tar.gz` (sha256[0:16] `ca24207d30449369`), `side/SIDE_RUNBOOK.md`; stage A dry-run PASS in the sandbox. |

Full test suite: `python3 scripts/gal/tests/test_defect_dd.py` gives **37/37 PASS** (`cert/test_defect_dd.log`). `defect_dd.py` selftest and `dd_bounds.py runtime` also PASS.

## 1. Changes (code)
- `defect_dd.py`:
  - `closure_rows` takes `T["ssrc"]` (the arb-rounded dd table) when the closure tables carry it, which is the default.
  - `DDDefect(ssrc="arb"|"float", contract="dd"|"ozaki")`, and `residual(..., mchunk)`.
  - `arb_reference(ssrc="arb"|"float")`.
  - New: `ozaki_matmul`, `OzStats`, the DDB `contract="ozaki"` path (fields contraction and per-m pairing), and q-chunking in `conv_fft_dd` (`DD_CONV_CELLS`).
- `dd_bounds.py`:
  - `runtime_bound` charges the Ozaki coefficient as extra depth.
  - The closure depth is +1, since ssrc is now a rounded table.
  - `ssrc` is added to `LINEAR_FLUSH`.
- `dd_tables.py`: unchanged. `ssrc_arb`/`ssrc_dd` (v23) were already there but not wired in.
- Tests:
  - New: `t_ssrc`, `t_ozaki`, `t_velocity_form`.
  - The float-sync tests now pass `ssrc="float"`, because they compare against float gal_core, which uses the scipy ssrc.

## 2. ssrc (REFEREE v22 92v2, 107 §4.3)
- **Enclosure.** I_m = ∫₁^∞ u^{-m} K₁(z₀u) I_m(z₀u) du is enclosed with `acb.integral` on [1, U_m] plus the elementary tail bound in the `dd_tables` header. The radius is ≤ 2.0e-39 at M = 12 and M = 48. The M = 48 build takes 14 s.
- **The float ssrc is not exact.** The scipy ssrc differs from the enclosure by up to **1.2e-13** (at m = ±2; relative 7.7e-11). Row A at k = 0 carries R·s_m·D. The row shift from switching ssrc:
  - **7.1e-12** on the M = 4 and M = 6 test states. That is ×10¹⁵ above the dd bound, so the "declared exact" treatment was not harmless.
  - At the real orbit I expect ≈ R·|Δs|·|D| ≈ 1e-11, which is **of the order of pol_k16's float residual (max 3.9e-12, ℓ² 9.0e-11)**. The ssrc error was therefore a leading defect term, not a rounding term.
- **Now.** The certified F_G uses the true s_m, and the ball radius plus the dd rounding (0.46 u²) enter the run-time bound like any table. x̄ was solved with the float ssrc, so its certified residual includes the gap automatically. Nothing is left to book.

## 3. B12 items
### 3.1 QF/(I−Q)F split: decision
`defect_cert.py` l.454–477 (`phys_split_IND`) uses a float64 Cholesky and stays **IND**. It must not feed Y. The certified route needs no Gram:
- **Y_S** = ‖𝒜_S R‖, where R is the certified row vector (|R_dd| + b elementwise).
  - The core inverse (certinv) acts on residual rows, so QF enters Y_S *measured*, never as 0 (107 R2 satisfied).
  - No projection has to be certified, because the rows already are the Petrov–Galerkin moments of F.
- **Y_T** uses the full ‖F‖. This is valid because Q is orthogonal in the stated norm, ℓ²((1+|k|))L²(r dr dθ) per 101 (the Q-orthogonal norm the ledger uses), so ‖(I−Q)F‖ ≤ ‖F‖. The cost is that the (I−Q) gain is not used.
- **Missing input.** A certified ‖F(x̄)‖ of the *continuum* residual. defect_dd evaluates projected rows only: the products are truncated to (K, M), and nothing is evaluated for r > 100. The rows bound QF; they do not bound F.
  - The route: pointwise F at certified points (exact products as in defect_cert Stage 1, adapted to the gal basis) plus an analytic tail for |k| > K, |m| > M.
  - Route P's K ≥ 28–33 requirement (93) applies to exactly this term.

### 3.2 Ozaki path (rigour)
- **Exact slices.** Rows (shared exponent along the contracted axis) are split into ρ-bit slices, with ρ = ⌊(53 − ⌈log₂ n⌉)/2⌋, **until the remainder is exactly 0** (checked; cap of 48 slices).
- **Exact GEMMs.** Each real GEMM of slices is exact: 2ρ + log₂ n ≤ 53, and the unit-exponent sum ≥ −1074 is checked. Products are accumulated in dd.
- **Error.** Since |s_t| ≤ 2|r_{t−1}| ≤ 2|x| (round to nearest onto the grid), |err| ≤ γ_{P′}·4·ns_x·ns_y·(|X|@|Y|ᵀ). Here |·| is exactly the ABS backend's value.
- **Booking.** `runtime_bound` adds ⌈coef/C_CMUL⌉ ops per contraction, times 4 contractions per chain.
- **Tests.** dd-Ozaki vs arb has relative error 7.9e-31 and 9.0e-32. The bound ratio is 3e-6 and 7e-7: the bound is loose by ~dL = 7.6e4–1.8e5, which is harmless (γ_L·T ≈ 1e-24·T). |Ozaki − tree| ≈ 1e-68.
- **Memory.** Slices take O(ns·(P+Q)·n). The GEMM temporary is capped at 64 MB (`DD_OZ_GEMM_BYTES`). The dd FFT is q-chunked (`DD_CONV_CELLS`), which is bitwise identical since the radial points q are independent.
- **Threads.** BLAS threads are set by the caller (16 on the pod).

### 3.3 Velocity form (103 l.39, 107 §3.3)
- `galerkin_rows`/`full_residual` have no pressure unknown or 1_A P̃ term; this is a source audit, done as a test.
- For gradients ∇π (m = 1, 2, 5; polynomial, exponential and harmonic π), the pairing ⟨∇π, Ay⟩ over all test rows is **6.6e-14 of the |·|-scale** in arb with the exact Gauss rule. That value is the quadrature error of ∫(πψ̄)′ for non-polynomial π. It is zero for polynomial πψ̄ within the rule's degree.
- So the D-row residual is π-invariant, and route P's velocity-form requirement holds on the defect side.

### 3.4 pol_k16 (real Re = 65 orbit)
- **Float gal_core** at (16,10,48,16): max |R| **3.93e-12**, ℓ² **9.00e-11** (both runs).
- **Certified dd run:** not completed in the sandbox (see the status table). A 2-core run with ~2 GB free is below the machine this needs.
- **Expected outcome**, from the M ≤ 8 tests where the bound/T_R is ~1e-29: the certified bound is ~1e-20 ≪ the float residual. The certified sup and ℓ² will therefore equal |R_dd|, which will differ from the float residual mainly by the ssrc shift in row A at k = 0 (§2).
- **Pod stage C0** runs it and reports per row class: dd_max, float_max, dd−float, bound_max and cert_{sup,l2}_upper.

### 3.5 Do the r = 100 closure rows survive in F?
- In F_G, the map certified here and the one gal_newton zeroes, **yes**: rows `trace_idx` are row A and row B.
- In the continuum F of the 105 parametrix, they are not NS equations. The interface enters instead through the core/exterior gluing, where the core's closure-row residual becomes the interface defect.
- **Consequence.** 107 §4.3 (i)–(iii) (X − X_true as a Z-term, the high-m remainder, the rank-58 pseudo-inverse) are *not moot* for F_G: they are the gap between F_G's closure and the true DtN, and they must be booked where the glued F is assembled.
- **Minimal missing input:** 105's explicit definition of x̄ on r > 100.
- **What B12 contributes:** ssrc is now exact. The DtN part (X, symbol mode at M < 350) is still a *declared operator datum*.

## 4. p29 (REFEREE 95 (a)–(c))
- **(a)** `fup(x)` = nextafter(float(x.upper()), +∞) is used for the Hankel remainder and the Kball radius, so it is outward.
- **(b)** `int_inv_arb.run_OS` is patched at import by an exact source substitution (asserted). It now prints `repr(fup(v))`, round-trip exact 17 digits, instead of 5-digit midpoints. Each log starts with the marker `P29FIX_UPPER=v27`.
  - `p29fix_merge.py` **fails** any family that contains a chunk without the marker; `--allow-mid` labels such families MIDPOINT.
  - `p29fix_diag.py --all` also queues every midpoint-printed chunk, so the v27 log directory is complete on its own.
- **(c)** The docstring now says 60–230.
- **Selftest** (`cert/p29fix_selftest_v27.log`): 6/6 Hankel overlaps, outward-rounding checks, and a check that the patch is applied. The sandbox dry run (bad plus midpoint chunk → rerun → merge) behaves as designed.

## 5. Side bundle
Contents are in `side/SIDE_RUNBOOK.md`: a private `side/gal` copy (the running Galerkin tree is untouched), p29fix v27, the pod_bench files, `defect_run.py` and `pol_k16.npz`. Stages:
- **A** p29
- **B** pod_bench at 16 threads, LIMIT = 50, SKIP = mp (stage 2b spawns 128 processes)
- **C0** pol_k16 defect
- **C** S2 defect after `s2_k16.done`

The whole tree runs under `taskset` on 32 CPUs, with a cgroup watchdog at 66 GB.

**S2 caveat:** S2 has K = 16, below the K ≥ 28–33 (route P; K ≥ 29 / ≥ 33 per REFEREE v22 93 (i)) needed for the (I−Q)F target. Its defect is a pipeline and scale check only.

## Self-referee
- The Ozaki-as-depth conversion assumes the γ_L model's per-op additivity (each op contributes ≤ c u² of its ABS value). This is the same assumption the tree path already uses. The original tree ops are *also* still counted, which is conservative.
- `|s_t| ≤ 2|x|` relies on the ExtractVector grid rounding to nearest, with ties giving |s| = 2|r|. It is tested elementwise only on random data; the proof is in the code header.
- `LIMIT = 50` for pod_bench against the pod cap of 71 GB with a 30 GB Galerkin job leaves no margin. The watchdog (66 GB) is the guard. If the watchdog fires, rerun B with `BENCH_LIMIT=15`.
- `SIDE_CPUS = 96-127` assumes the Galerkin job is not pinned there. The runbook says how to check.
- B12e is honestly OPEN: no certified number exists yet for the real orbit.
