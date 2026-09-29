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
