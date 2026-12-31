# The Strouhal prize (PPL 010) — a computer-assisted proof for Re = 50

Programs, data, output and working notes for a proof of Ridgway Scott's Strouhal Prize problem (PPL 010): existence of a nonconstant time-periodic flow of a two-dimensional viscous fluid past a cylinder. The proof is of Newton–Kantorovich type. A very accurate approximate solution is computed, and it is shown that an exact solution lies next to it.

**Start here: [`prod/final_proof/918_proof_at_a_glance.md`](prod/final_proof/918_proof_at_a_glance.md).** It states the theorem, lists the steps, and says which document and which program belongs to which step.

**Status, 30 December 2026.** Every step is done, with an upper bound for every number. The last inequality holds with a margin of 28 per cent (4b‖F(ū)‖ ≤ 0.716 < 1). Every large computation has been repeated with a second program, and the lemmas have been derived a second time (documents 922 and 923). The complete proof is written as a paper of 61 pages, with a proof of every lemma: [`prod/final_proof/paper/strouhal.pdf`](prod/final_proof/paper/strouhal.pdf). No other person has checked the lemmas or the programs yet, so this should be treated as a draft of a proof.

## Where to find things

| What | Where |
|---|---|
| **The proof as a paper** | [`paper/strouhal.pdf`](prod/final_proof/paper/strouhal.pdf), source in `prod/final_proof/paper/` |
| Overview of the proof | [`918_proof_at_a_glance.md`](prod/final_proof/918_proof_at_a_glance.md) |
| The abstract theorem | [`908_closing_inequality.md`](prod/final_proof/908_closing_inequality.md), §§3–5 |
| The inequality for the adjoint operator (condition (A)) | [`909`](prod/final_proof/909_condition_A_all_fields.md) (structure), [`916`](prod/final_proof/916_condition_A_with_error_bounds.md) (with all errors), [`919`](prod/final_proof/919_second_program_for_A.md) (second program) |
| The approximate flow and its error | [`910`](prod/final_proof/910_far_wake.md), [`913`](prod/final_proof/913_two_integrations.md), [`914`](prod/final_proof/914_guaranteed_residual.md), [`921`](prod/final_proof/921_second_bound_for_the_residuals.md) (second bound) |
| The 35 approximate solutions | [`915`](prod/final_proof/915_solutions_from_above.md) |
| The steady flow far away, the last inequality | [`912`](prod/final_proof/912_steady_far_wake.md), [`917`](prod/final_proof/917_crude_closing_inequality.md), [`920`](prod/final_proof/920_second_program_for_the_five_forms.md) (second program for the forms), [`922`](prod/final_proof/922_the_last_lemmas_again.md) (repairs, final constant) |
| What was added for the complete paper | [`923`](prod/final_proof/923_the_complete_paper.md) |
| Programs and logs | `prod/final_proof/scripts/a908/`, `prod/final_proof/scripts/a909/`, `prod/final_proof/scripts/a919/` to `a923/` |
| Data (flow, functionals, solutions) | `prod/final_proof/data/re50/final/` and `prod/final_proof/data/re50/run915/` |
| **How to repeat the computations** | [`REPRODUCE.md`](prod/final_proof/REPRODUCE.md) |
| Guide to the folder and to the older documents | [`prod/final_proof/README.md`](prod/final_proof/README.md) |

Documents 00–905 belong to an earlier attempt at Re = 65. It was not finished and is not used. It is kept for the record.

## Layout

- `prod/final_proof/` — the proof. The rest of `prod/` (ledgers, ASM_* component notes, `prod/pod_results/`) belongs to the attempt at Re = 65.
- `notes/`, `dnsval/` — earlier notes and DNS validation.
- Top-level `*.py`, `*.log`, `*.json`, `*.out` — scratch scripts and run output from the early
  phases, kept in place because older docs cite them by path.
- `prod/data/sol329.npz` is the same file as
  `prod/final_proof/scripts/a329/sol329_K3_N96_H0.125_Q0.npz` (sha256 57103f04…), kept as a plain copy.
