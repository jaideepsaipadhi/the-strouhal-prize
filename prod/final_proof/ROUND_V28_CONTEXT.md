# Round v28 shared context (read first; supersedes v27 context)
Read ROUND_V27_CONTEXT.md for rules/paths, 02_LEAF_LEDGER.md v26–v27, REFEREE_LOG entries "2026-09-29 — 130–133 / 134–137 / 138–141 / 142–145 / 147/148/patch".
CONSISTENCY DECISIONS (all agents use these unless your task is to challenge them — then say so explicitly):
- Ω := 0.4414354323 (pol_k16 Newton root, 16,10,48,16). NOTE: pod S2 DNS at 16,14,160 gives St≈0.13896 (Ω≈0.4366), Cd≈1.364 — M=48 orbit is ~1% off; treat pol_k16 numbers as provisional, report sensitivity to Ω∈[0.436,0.442].
- k=0 exterior space := 130's bordered space X₀ = span{drag, lift Oseenlet} ⊕ div-free L² remainder (Lemma R reference bound).
- Core edge := Oseen-DtN (exact Jacobi–Anger, as in scripts/gal gal_bc) at R₂=100; Dirichlet at R_e≈1000 is the fallback only.
- Core border := 2-D (phase + amplitude/Landau mode) — new.
Pod: S2 running (S2 DNS resuming, then Newton ~30 GB). Side jobs ≤32 cores, ≤15 GB, must not pin CPUs 96–127 blindly.
Rules as v27: don't edit 02_LEAF_LEDGER.md; own only the files named; local runs <10 min (≤40 min total with bg+poll); doc with status table + self-referee; final ≤150 words.
