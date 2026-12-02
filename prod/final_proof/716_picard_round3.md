# 716 — Closure Picard round 3: the gluing term stalls near 2e-4 (plain Picard ×1.35 this round)

Round 3: gal re-solved with g(W₂) (Newton 5.7e-5 → 5.7e-6 → 9.8e-7, /tmp/R48M176c/orbit.npz), then W₃ from it, then glue.py on g(W₃) vs g(W₂).
| round | max |δg| (where) | gluing bound, best d | ratio |
|---|---|---|---|---|
| 1: g(W₁) vs padded g48_M176 | 3.4e-5 (k=0, m=129–131: padding artefact) | 6.8e-4 (d=8) | — |
| 2: g(W₂) vs g(W₁) | 1.8e-5 (k=0, m=2–4) | 2.5e-4 (d=8) | 2.7 |
| 3: g(W₃) vs g(W₂) | 8.8e-6 (k=±1, m=±1, ±2) | **1.85e-4** (d=8) | **1.35** |
max |δg| halves per round, but the gluing bound improves only ×1.35. The remaining mismatch has moved to k = ±1 at low m, where the kΩ‖χδψ‖ term
weighs heavily (low m means δψ ~ δg/(2|m|) is large and extends deep into the annulus). This is the slow Picard behaviour 508 saw at R = 100
(a near −1 eigenvalue in the k = 1 row-A data), and plain Picard will crawl.

Against the budget Y ≲ 1e-4 (bY route): **over by ~2×**, and it will not fix itself quickly.
Ways out, in order of cost:
1. **Sharper V′ evaluation of the gluing term.** glue.py uses a triangle bound with an explicit h per term. The exact dual
   ‖F‖_{V′} = min{‖h‖ : Δ²-type pairing} per (k, m) (the 509c Green dual, mode by mode on the annulus) is likely smaller by a factor of a few,
   because the ∂_t and advection pieces partly cancel in Ū·∇ + ∂_t for a nearly convected mismatch.
2. **Y₀ = ‖A F‖ instead of b·‖F‖** (514): the gluing forcing sits at r ≈ 44–48, where its Newton correction is harmonic-like and decays inward.
   The b·Y route throws away a factor that is probably large. It costs one extra column of the dense machinery.
3. **Secant/Anderson on g** (508's Ls3–Ls5), aimed at the k = 1 low-m entries.
Disc Y (712) has to be recomputed on the final orbit anyway.
