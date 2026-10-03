# ENRICH_VERIFY — adversarial verification of the v91 enrichment merge (2026-10-02)

Scratch artefacts: /tmp/claude-0/v/ (scripts ident.py, embed.py, step.py, pcT.py; logs g_plain/g_enr/e2/g_p10/e_p10.log).
Pre-merge reference tree: /tmp/claude-0/oldtree/gal (every *.bak_v91 restored, gal_oscquad.py removed).
Machine: 2 cores, 7 GB. Small case: GAL_R=300, GAL_RE=65, GAL_GRADE=40,30, size 6,p,24,2, GAL_ENRICH=40,-0.396,2:-0.446
(token X40.0:-0.396:2@-0.446, nb=0 default, enr elems 6..13, ramps at vertices 6 and 14, 21 shared vertex slots).

| # | check | verdict |
|---|---|---|
| 1a | pytest suite + tests/test_enrich*.py, GAL_ENRICH unset | PASS (all pytest files rc=0; script-style test_bc, test_defect_dd_0F, test_defect_dd_k0arb, test_gal_bc_0F, test_manufactured, test_dd_bounds_R rc=0) |
| 1b | tests/test_pc_speed.py local (existing suite, script-style) | **FAIL** — `PROCS=2 max rel diff vs OFF 1.66e-12 bitwise=False`, AssertionError. Pre-merge tree: 0.00e+00 bitwise=True for all 4 configs. Regression from v90 guard: GAL_PC_THREADS unset now gives T=floor(cores/P)=1 in workers instead of inherit. |
| 1c | residual / jac_action / PC apply / x_len / size_str vs *.bak_v91, size 12,6,24,2 at r300.npz | PASS — all bitwise equal (np.array_equal and tobytes) |
| 2a | jcheck.py at enriched 6,6,24,2 (state = plain solution embedded) | PASS — Omega 1.1e-13, random 1.8e-15, residual dir 1.7e-13, harmonic slots 1.5e-15..1.9e-15, enr k=0 5e-17, k=1 4e-16, k=2 3e-16 (h=1e-4). Note: jcheck "harmonic slot 0/1" are skipped as zero directions (minor, B3). |
| 2b | P_S / reality | PASS (test_enrich_integration::test_core_zero_enr_reality_k0, P4 tests; R[K,:,enr]==c exact) |
| 2c | border/trace rows enr columns | PASS — gal_bc._node_row at r=1 and r=R, d=0..2, k=±1,±2: 0 nonzero enr entries; enr functions at r=1,R are exactly 0, at r_e=40 ≤2e-17 (d≤2) |
| 3 | manufactured e^{iκr}·envelope on wide elements, equal p | **PARTIAL** — spec-style f (P1 test 5 form), rel max err on far region: h=30,p=12: poly 1.3e-3, nb=0 (default) **2.3e-7**, nb=1 2.1e-8, nb=2 2.4e-9, all 5.9e-12; h=30,p=10: poly 1.6e-2, nb=0 1.9e-6, nb=1 2.2e-7, nb=2 2.7e-8, all 2.5e-10; h=25,p=10 (last elem 300..310): nb=all 1.1e-7 (P1 test claims ≤1e-10 on its own layout). ~1e-8 at default nb=0 NOT reached; spec v91(b) "nb=0 3.9e-8" not reproduced. With a sharper C∞ cut-off in the envelope, all enriched variants stall at 1e-4..1e-5 (global-L2 pollution from the transition). |
| 4 | tiny-orbit acceptance (seed r300.npz) | **FAIL** — see below |
| 5a | plain→enriched embedding | PASS — prolong_gal(6,6,24,2,G40:30,X0 → enriched): max field diff over k=−2..2, 3001 radii = **0.0**, enr coeffs 0; poly-row residual 5.2e-11 (plain 2.8e-11) |
| 5b | mismatched token refusal | PASS — gc.check_meta and gn.check_enrich_meta both refuse X0 and X40.0:-0.4 against an X40.0:-0.396:2@-0.446 checkpoint |
| 6a | guard choose_PT sanity | PASS with remarks — 15 cores/56 GB: K=8 → P5 T3; K=2 → P3 T5; K=0 → P1 T15; tight memory → P1 T6. Remarks: explicit GAL_PC_THREADS=2 with P=2 on 2 cores gives P·T=4/2 (oversubscription, A3); procs=2 request returns P=1,T=15,conc=9 (legal per "maximise P·T", but surprising). |
| 6b | PC apply identical T=1 vs T>1 (enriched 6,6,8,2, mode oseen) | **FAIL** — OFF vs {PROCS=2,T=1}: 2.48e-10 rel; OFF vs {PROCS=1,T=2}: bitwise; {PROCS=2,T=0 inherit}: bitwise; {auto,T=2}: bitwise. I.e. BLAS thread count changes the PC by 2.5e-10 on an enriched size (plain: 1.7e-12). |
| 7 | certification hooks | PASS — dd_bounds.cert_enrich_bounds(basis) returns e→(sup|W^(d)|, d=0..4) for all 8 enr elems in 1.0 s; sampled (10⁴ pts/elem, k=1,2, d=0..4) / bound max 0.837; defect_dd.enrich_qerr = 9.6e-18 each; dd_enrich_W vs float worst rel 7.5e-15; sec_enrich runs |

## Check 4 detail (tiny orbit)
- Plain graded 6,6,24,2,G40:30 from r300.npz: quadratic, |R| 5.8 → 0.41 → 8.6e-3 → 8.7e-6 → 2.8e-11 (4 its, lam=1).
- Enriched same size from r300.npz: |R| 5.84 → 4.60 → 4.25 → 4.23 (lam 0.25, 0.25, 0.0625), killed at 10 min. **Stalls.**
- Enriched from the converged plain solution embedded exactly (|R|=0.51, all in enr rows): 8 its, lam mostly 0.25,
  ends 6.5e-2, converged=False.
- Enriched p=10 (6,10,24,2, GAL_PC_BM=8) from converged plain p=10: 0.19 → 0.17 → 0.16 → 0.14 → 4.8e-2 → 3.9e-2 →
  1.6e-2 → 3.7e-3 → 2.3e-3 → 6.4e-4 (9 its, lam 0.25/0.25/0.5/…/0.5). Linear at best, **not quadratic**.
- Diagnosis: J is exact (2a) and the PC is good (|J P v − v|/|v| = 4e-7, 3e-6; GMRES to 3e-10 in 5 its). The exact
  Newton step from the embedded plain solution has coefficient norm |s|=14.0 vs |x|=6.6 (poly part 23, enr part 15.5
  — large cancelling coefficients), field change 0.025 vs max|ψ_1|=0.065 *including the unenriched near field*;
  |R(x+ts)|/|R0| = 0.999, 0.990, 0.901, 0.803, 1.26, 4.62 for t = 1e-3, 1e-2, 0.1, 0.25, 0.5, 1 (linear model valid
  only to t≈0.1). Col-scaled k=1 Gram cond 6e4 on this basis (so the stall is not only Gram conditioning).
- def350 per-element far defect, enriched vs plain: **NOT RUN** — no converged enriched orbit exists (blocked by B1).
- PC cost: enriched 6,6,24,2 LU nnz 1.01e8 / build 196 s vs plain 5.5e7 / 78 s for n 88 vs 61; p=10 enriched needed
  bm=8 (bm=16 > 6 GB) — the appended enr slots destroy the radial band (A4).

## Defects to fix — two independent groups (disjoint files)

### Group A — files: gal_pc_par.py, gal_pc.py, gal_pcmf.py, tests/test_pc_speed.py, tests/test_enrich_P6.py
A1. Bitwise regression (1b): with GAL_PC_THREADS/GAL_PC_PROCS_THREADS unset, workers must inherit the parent's BLAS
    threads (T=0, legacy) — or the parent must run with the same T — so `tests/test_pc_speed.py local` is bitwise again.
    Only GAL_PC_PROCS=auto or an explicit GAL_PC_THREADS may change thread counts.
A2. T-dependence (6b): PC action differs 2.5e-10 rel between BLAS T=1 and T=2 on an enriched size. Make T affect only
    the GIL-free SuperLU column chunking / concurrent factorisations (bitwise by construction) and pin BLAS threads for
    assembly/Woodbury to one fixed value independent of T; add an enriched T=1 vs T=2 bitwise test to test_enrich_P6.
A3. With explicit T_req, choose_PT must keep P·T ≤ cores (observed P=2,T=2 on 2 cores); cap P ≤ cores // T_req.
A4. Enriched PC fill: order enrichment dofs element-locally inside the PC (permutation in element_dofs/packing) so the
    LU band matches the plain case; target LU nnz ≈ plain × (n/n_poly). Report nnz before/after at 6,6,24,2.

### Group B — files: gal_basis.py, gal_core.py, gal_newton.py, jcheck.py, kappa.py, ENRICH_SPEC.md, ENRICH_INTEGRATION.md, tests/test_enrich_P1.py, tests/test_enrich_integration.py
B1. Enriched Newton does not converge quadratically on the real R=300 orbit (check 4) even with exact J and a good PC:
    the Newton step consists of large cancelling poly/enr coefficients and moves the unenriched near field by ~40 %.
    Fix candidates: per-element orthogonalisation of g·N against the element's polynomial span (remove the
    near-dependent component; slot keeps C² support), column normalisation of enr slots in pack/unpack, then re-test
    with gal_newton from /tmp/claude-0/sd/r300.npz at 6,6,24,2 and 6,10,24,2 (GAL_PC_BM=8). Acceptance: lam=1 and
    quadratic tail; then run def350 on plain vs enriched and report per-element far defects (blocked item 4).
B2. Accuracy claims (3): default nb=0 gives 2.3e-7 (h30,p12) / 1.9e-6 (h30,p10), not the 3.9e-8 in ENRICH_SPEC v91(b);
    correct the spec numbers (or the basis) and make test_enrich_P1::test_projection layout-robust (h=25,p=10 with a
    300..310 edge element gives 1.1e-7 for nb=all vs the asserted 1e-10).
B3. jcheck.py: "harmonic slot 0/1" directions are skipped as zero (pack_x folds k<0); perturb k ≥ 0 slots via
    make_real/P_S as the enr loop already does.
B4. ENRICH_INTEGRATION.md: "existing suite all rc=0" is false (test_pc_speed fails, A1); "smoke converges
    quadratically" holds only for the Re=10 manufactured problem — record check 4 results.

## Fix A (v92, group A: gal_pc.py, gal_pc_par.py, tests/test_enrich_P6.py; gal_pcmf.py unchanged)
- A1: build_oseen keeps T=0 (inherit, legacy) unless GAL_PC_THREADS/GAL_PC_PROCS_THREADS is set or GAL_PC_PROCS=auto.
  `tests/test_pc_speed.py local`: all 4 configs 0.00e+00 bitwise=True, OK.
- A2: T never touches BLAS/OpenMP pools (threadpoolctl/OMP env removed from worker and in-process paths; BLAS is
  the parent's, fixed, independent of T). Woodbury column-chunked SuperLU solve removed from gal_pc._sb: it was NOT
  bitwise (multi-RHS gstrs blocks through BLAS; 2.9e-15 rel at 8,8,24,3 T=2). T now only drives concurrent per-k
  factorisations (conc) and per-k apply solves (ordered tmap, results gathered in k order).
  vs *.bak_v91 at 8,8,24,3 (wake_state): OFF, PROCS=2, THREADS=2, PROCS=auto, PROCS=2+THREADS=2 all np.array_equal.
  New test test_enriched_T_independent_bitwise (6,6,8,2, n_enr=27, R300 grade 40,30): OFF vs {P2T1, P1T2, P2T2, P2,
  auto} all bitwise. test_off_identical_and_threaded_equal tightened from 1e-12 to array_equal.
- A3: choose_PT caps P <= cores // T_req for explicit T (PROCS=2,THREADS=2 on 2 cores -> P=1,T=2); new parametrised
  test_guard_explicit_T_respects_cores.
- A4 (enriched PC fill / element-local enr ordering): NOT done in this pass.
- Suite: all pytest files pass (test_enrich_P6 39 passed); script-style test_bc, test_defect_dd_0F,
  test_defect_dd_k0arb, test_gal_bc_0F, test_manufactured, test_dd_bounds_R rc=0; test_pc_speed local OK.

## Fix B — B1 diagnosis (2026-10-02). Verdict: NOT FIXED. Cause is not the basis; no code change kept.
Scripts/logs: /tmp/claude-0/fb/ (gram.py, nn.py, trunc.py, parts.py, vort.py, phase.py, cmp.py; *.log). Shared 2-core box
(group A running too): one PC build took 370–600 s, so each test below is a single run.
Resolved plain reference: ref15 = 6,10,24,2,G40:15 (GAL_PC_BM=2) from g_p10. |R| 2.18 → 0.21 → 0.11 → 2.4e-2 → 3.6e-3 →
7.0e-5, all lam=1. Ω 0.473630, Cd 1.507781.

| test | result |
|---|---|
| conditioning, scaled k=1 SVD on [40,300] | p6: cond 2.8e3; p10: 2.0e6. Smallest singular vectors = the 3 RAMP slots at vertices 6/14 (q=0,1,2 nearly dependent: (g−T2g) is dominated by the polynomial T2g·N, rms 5–6 vs 0.6 for the other slots). With no ramps, p10 cond 4.6e4; the remaining near-null directions are interior g·N_{i,0/1} (inherent: a p=10 polynomial resolves g to ~1e-4). |
| J spectrum (eigs of PC≈J⁻¹, p6) | enriched: |λ|min ≈ 5e-7 with near-null eigvectors whose field is 1e-5 (pure basis near-dependence); plain: |λ|min 6.7e-6 with a physical O(0.3) field (k=0) |
| **are the near-null directions the cause?** Remove all components of the verifier's exact step s along scaled-SVD singular values < 1e-4 / 1e-3 (coefficients change by more than |s|) | line |R(x+ts)|/|R0| at t=.25/.5/1 = 0.80/1.26/4.62 for every truncation, i.e. **unchanged ⇒ no**. Column scaling and per-element orthogonalisation change only coefficients inside the same span (Newton is affine-invariant), so they cannot help either. |
| field size of s (p6, from embedded plain) | k=1 near-field (r<40) vorticity change 3.2e-2 vs the state's 8.8e-2 (36%); k=2 70%; ζ′ far ×3. The k=1 m=0 part is needed by the linear model (dropping it gives lin res 4.2). s also adds a nearly constant ψ_{1,0} ≈ 0.009 over [40,300]. This is a genuine field-level step with a strong quadratic term, not cancelling coefficients. |
| inexact forcing (EW eta up to 0.5, stale PC): p10 resumed at 6.4e-4 with eta=1e-3 | it 10: 6.41e-4 → 3.82e-4 at lam=1, i.e. **not quadratic even with near-exact steps** |
| tight forcing, p6, resumed at 6.5e-2 (eta ≤1e-2, PC age 1, bm=4) | 6.45e-2 → 5.75e-2, lam 0.25 |
| κ taken from the tiny orbit's own phase rate (ref15: κ_1 ≈ −0.50, κ_2 ≈ −0.975 ≈ 2κ_1; the token uses −0.396/−0.446) | p6 X40:-0.49:2@-0.975 from embedded plain: 0.674 → 0.601 → 0.440 → 0.416 → 0.371 → 0.281 → 0.132 → 0.107 (lam .25/.5/.25/.25/.5/1/.25): still crawling |
| no ramps (temporary toggle) p10 from embedded g_p10, eta 1e-3 | 0.171 → 0.164 → 0.162 (lam 0.0625 ×2) |
| seed = resolved reference ref15 prolonged to enriched p10 (|R|0=0.102), eta ≤1e-2 | 0.102 → 0.0987 → 0.0972 (lam 0.0625, 0.03125) |

Conclusion: the enriched discrete orbit problem is strongly nonlinear in field terms. A Newton step changes the k=1
near field by tens of percent, and the quadratic basin is tiny even from a resolved seed. Exact J, a good PC, tight
forcing, removing near-null directions, removing ramps and κ matched to this orbit each fail to restore quadratic
convergence. Neither the basis conditioning nor the Newton driver causes the stall. The resolved plain basis
(ref15, same seed) converges quadratically. That points to the enriched formulation itself. Working hypothesis, not
proved: on the enriched elements the factor e^{iκr} removes the oscillation and leaves a Galerkin-central discretisation
of an almost pure advection problem for the envelope. Its symbol is i(kΩ+κU)+νκ², which is near null when κ≈−kΩ/U and
is detuned by the k=0 mean flow U. That makes the far-wave/mean-flow coupling stiff and nonlinear. Next tests, which
need group B formulation work and were not done here: (i) an upwind or SUPG-type test function on enriched rows;
(ii) enrich only k=1 with κ_2=2κ_1; (iii) continuation in the enrichment strength (scale the enr columns by s∈[0,1]).
- Ramps: removing them lowers the p10 scaled cond from 2e6 to 4.6e4 but does not change Newton. The experimental toggle
  was reverted (it would change n under an unchanged token). gal_basis/gal_core/gal_newton/gal_oscquad are unchanged.
- def350, indicative only. The enriched orbit is NOT converged: /tmp/claude-0/fb/p10t.npz, |R|=3.8e-4. Plain is
  g_p10 at 4e-11. Far k=0 B_sm,e plain → enriched: e6 0.363 → 0.158, e7 0.378 → 0.196, e8 0.272 → 0.197,
  e9–e12 about unchanged (0.21–0.25 → 0.20–0.25), e13 0.312 → 0.306. The edge element e14 (unenriched) dominates both:
  1.11 → 1.16, 64% → 77% of B_int. B_int is 1.467 → 1.388. Enriched-element bubble tail last/max improves from 0.1 to
  7e-4. So the far defect drops about 2× on e6–e8 only, and the total is set by the edge element.
- B2 (docs): ENRICH_SPEC v91(b) numbers corrected to the check 3 values (nb ≥ 1 is needed for ~1e-8). Default nb is still 0.
  ENRICH_SPEC v91(d) now warns that a rigid street has κ_k = k·κ_1 (seen on the tiny orbit) and that the k-independent
  R300 list needs re-checking. ENRICH_INTEGRATION's two false claims are annotated (B4). B3, jcheck.py, and the tests/
  edits are not done: those files are outside this agent's file list.
