# final_proof

## The proof for Re = 50 (documents 906–923)

**The complete proof is written as a paper: [`paper/strouhal.pdf`](paper/strouhal.pdf).** The numbered documents contain more detail, the history and the checks. Read [`918`](918_proof_at_a_glance.md) first. The logical order of the others is this.

| step | document | what it contains |
|---|---|---|
| idea | [906](906_energy_mode_duality.md), [907](907_material_multiplier.md) | why an inequality for the adjoint operator plus a few computed solutions is enough. Only background, nothing is quoted from here |
| 1, 2 | [908](908_closing_inequality.md) | Theorem D″ (right inverse), Theorem C (fixed point), Lemma V. Its numbers are outdated |
| 3 | [909](909_condition_A_all_fields.md) | the multiplier, the form of (A), the reduction to a finite matrix |
| 4 | [916](916_condition_A_with_error_bounds.md) | (A) with every error bounded |
| 5 | [910](910_far_wake.md), [912](912_steady_far_wake.md) §9 | the approximate flow; the explicit wake |
| 6 | [913](913_two_integrations.md), [914](914_guaranteed_residual.md) | the error of the approximate flow, from above |
| 7 | [915](915_solutions_from_above.md) | the 35 approximate solutions and their error |
| – | [911](911_certificates_and_test_norm.md) | first version of step 7 and of the last inequality. Replaced by 915 and 917 |
| 8–10 | [912](912_steady_far_wake.md) §§1–5, 8, [917](917_crude_closing_inequality.md) | the steady flow far away; all constants; the last inequality |
| check of 4 (and 6, 7) | [919](919_second_program_for_A.md) | a second program for (A), written from scratch; test fields for the residuals |
| check of 8 | [920](920_second_program_for_the_five_forms.md) | the second program for the five forms behind b; correction of b |
| check of 6, 7 | [921](921_second_bound_for_the_residuals.md) | a second upper bound for the errors of the flow and of the 35 solutions |
| check of 10 | [922](922_the_last_lemmas_again.md) | the lemmas derived again, with seven small repairs; the final value of b |
| check of 4–10 | [923](923_the_complete_paper.md) | the paper with full proofs; the last computations without error bounds replaced; what was found and repaired on the way |

Earlier documents contain numbers that later ones replace. If two documents disagree, the one with the higher number counts.

**How to repeat the computations.** [`REPRODUCE.md`](REPRODUCE.md) says how to set everything up, how to repeat the short programs with one command, and how to run the large ones. Every program is in `scripts/a908/` or `scripts/a909/`, the second program for (A) in `scripts/a919/`, for the five forms in `scripts/a920/`, for the errors in `scripts/a921/`. The last inequality is `scripts/a922/last.py` and `last_arb.py`. The auxiliary computations with guaranteed bounds are in `scripts/a923/`. The run scripts with all parameters are in `scripts/a908/run914/`, `run915/` and `scripts/a909/run916/`, `run917/`, together with the logs. The data are in `data/re50/`. The programs need Python with numpy, scipy and python-flint, and a C compiler; two processors and 8 GB of memory are enough.

---

# The older attempt at Re = 65 (documents 00–905)

Not finished and not used for the proof above. The rest of this page is the old guide, unchanged.

# final_proof — PPL 010, Re = 65 periodic orbit (assembly folder)

This folder holds the proof as it currently stands. Nothing enters a numbered file until it has been refereed.
`sources/` holds the working documents it draws on (frozen copies, 2026-09-26). `scripts/` holds the code a number came from.

## Status tags (the same tags as ASM_THEOREM.md)

- **PROVED**: a written proof is in this folder, and a referee found no gap.
- **COMPUTED-RIGOROUS**: an interval (arb/mpmath-iv) computation of the exact quantity, at Re = 65.
- **INDICATIVE**: a number exists, but it is floating point, taken at the wrong Re or norm, or taken on the wrong orbit.
- **CONDITIONAL**: proved, given a named input that is not yet available (usually a sup-norm of x̄).
- **MISSING** / **BROKEN**: no proof yet, or the current route is known to fail.

## Files

| file | contents | state |
|---|---|---|
| 00_THEOREM.md | theorem statement at Re = 65, conventions | drafted, refereed |
| 01_NK_FRAMEWORK.md | the NK/radii-polynomial theorem, F exactly quadratic, Lip(DF) ≤ 1 | loaded from ASM_THEOREM §§3, 8–10 |
| 02_LEAF_LEDGER.md | every leaf, with its status, source file and Re = 65 impact | master table |
| 03_FARWAKE_A.md | group A (far-wake inverse), with the Re = 65 re-certification | loaded, refereed |
| 04_TAIL_LEMMA.md | the sectorial large-k bound (new, 2026-09-26) | PROVED (L² form), referee notes |
| 05_ORBIT_XBAR.md | how x̄ is obtained: FreeFEM, then transfer, then Newton | pipeline; x̄ pending |
| REFEREE_LOG.md | every referee decision, dated | running |

## Rules

1. Every number carries its tag and the script that produced it.
2. The x̄-dependent leaves stay CONDITIONAL until x̄ exists.
3. A corrected claim is kept with the correction in REFEREE_LOG, not deleted.
