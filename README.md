# PPL 010 — Strouhal Prize workspace

Working repository for Ridgway Scott's Strouhal Prize (PPL 010): existence of a nonconstant
time-periodic 2D Navier–Stokes flow past a cylinder, attacked at Re = 65 by a computer-assisted
Newton–Kantorovich proof around a numerically computed periodic orbit.

## Where to start

| What | Where |
|---|---|
| The proof as it currently stands | [`prod/final_proof/`](prod/final_proof/) — read its [README](prod/final_proof/README.md) first |
| Theorem statement | [`prod/final_proof/00_THEOREM.md`](prod/final_proof/00_THEOREM.md) |
| Status of every leaf (master table, ledger v55) | [`prod/final_proof/02_LEAF_LEDGER.md`](prod/final_proof/02_LEAF_LEDGER.md) |
| Referee decisions, dated | [`prod/final_proof/REFEREE_LOG.md`](prod/final_proof/REFEREE_LOG.md) |
| Latest numbered docs | `prod/final_proof/248`–`252_*.md` |
| Scripts behind each number | `prod/final_proof/scripts/` and `prod/final_proof/scratch_scripts/` |
| Pod run outputs (orbits, logs) | [`prod/pod_results/`](prod/pod_results/) |
| Large solution data | `prod/data/` |

## Layout

- `prod/` — the active proof workspace (`final_proof/`, ledgers, ASM_* component notes).
- `notes/`, `dnsval/` — earlier notes and DNS validation.
- Top-level `*.py`, `*.log`, `*.json`, `*.out` — scratch scripts and run output from the early
  phases, kept in place because older docs cite them by path.

Status tags used throughout: PROVED, COMPUTED-RIGOROUS, INDICATIVE, CONDITIONAL, MISSING/BROKEN
(defined in `prod/final_proof/README.md`).
