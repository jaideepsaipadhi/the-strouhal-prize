# PPL 010 Strouhal prize — computer-assisted proof workspace (Re = 65, R0 = 300)

Private working archive for Ridgway Scott's Strouhal Prize (PPL 010): existence of a nonconstant
time-periodic 2D Navier–Stokes flow past a cylinder, attacked at Re = 65 by a computer-assisted
Newton–Kantorovich proof around a numerically computed periodic orbit. Large files (> 50 MB) are
stored with Git LFS.

## Where to start

| What | Where |
|---|---|
| Theorem statement | [`prod/final_proof/00_THEOREM.md`](prod/final_proof/00_THEOREM.md) |
| Master ledger (latest entries at the bottom) | [`prod/final_proof/02_LEAF_LEDGER.md`](prod/final_proof/02_LEAF_LEDGER.md) |
| Assembly checklist | [`prod/final_proof/scripts/a379/380_THRESHOLDS.md`](prod/final_proof/scripts/a379/380_THRESHOLDS.md) |
| Folder guide and status tags | [`prod/final_proof/README.md`](prod/final_proof/README.md) |
| Referee decisions, dated | [`prod/final_proof/REFEREE_LOG.md`](prod/final_proof/REFEREE_LOG.md) |
| Numbered proof docs | `prod/final_proof/NNN_*.md`; later docs sit with their scripts in `prod/final_proof/scripts/aNNN/` |
| Scripts behind each number | `prod/final_proof/scripts/a***/`, `scratch_scripts/`, and the `gal/` solver |
| Certificates | `prod/final_proof/cert/` |
| Pod run outputs (2026-09-30: orbits, logs) | [`prod/pod_results/`](prod/pod_results/) |

## Layout

- `prod/` — the active proof workspace (`final_proof/`, ledgers, ASM_* component notes).
- `notes/`, `dnsval/` — earlier notes and DNS validation.
- Top-level `*.py`, `*.log`, `*.json`, `*.out` — scratch scripts and run output from the early
  phases, kept in place because older docs cite them by path.
- `prod/data/sol329.npz` is the same file as
  `prod/final_proof/scripts/a329/sol329_K3_N96_H0.125_Q0.npz` (sha256 57103f04…), kept as a plain copy.
