# 421 — Street (k ≠ 0) exterior at R₀ = 100: the trace amplitude is ~10× past the street lemma's fold. R₀ = 100 is not viable for the street side

Status 2026-11-18. RUN (a412/a1.py; float, IND).
A_k(r) = r√ν (∫|ω_k(r, θ)|² e^{βη²} dη)^{1/2} over |η| ≤ 6 (the 242/312 trace definition; 312 runs used β = 1/8).

| orbit | r | A₁ (β = 1/8) | A₁ (β = 1/4) | A₂ (β = 1/8) |
|---|---|---|---|---|
| R180, 16,10,48,10 | 100 | **1.55** | 3.22 | 7.5e-2 |
| R180 | 140 | 0.61 | 2.68 | 1.4e-2 |
| R180 | 160 | 0.36 | 1.78 | 6.1e-3 |
| R100 coupled round 3 (cpg3) | 95 | 1.36 | 2.47 | 7.9e-2 |
| R100 cpg3 | 60 | 1.49 | 2.99 | 0.18 |
| (Re 65, R300 clean trace, 343) | 280 | 0.113 | — | 2.5e-4 |

**The street lemma's envelope model (305/312/325/343) has no solution above A₁* ≈ 0.15–0.29 (fold; 0.07 at c_N 7.47).** At r = 100 the Re 50 street has
A₁ ≈ 1.4–1.5 — five to ten times past the fold. Docs 404–406 lowered R₀ using the **k = 0** (group-A) loop only; 406 listed the street at r = 100 as "OWED". It fails.
Extrapolating the R180 decay (≈ 0.025/unit, the 160 value is boundary-polluted) puts A₁ ≈ 0.2 near r ≈ 185–195 and ≈ 0.1 near r ≈ 210–220.

## Consequences
- The perturbative street lemma needs the k ≠ 0 hand-off at **R_s ≳ 200–220** at Re 50, whatever group A does at k = 0.
- Either (a) the proof's exterior split becomes k-dependent — group A (k = 0) from R₀ = 100, street lemma from R_s ≈ 220, with the k ≠ 0 field on 100 < x < 220 inside the
  **certified** region (the W solver's street, with a certified linear inverse in wake coordinates — new machinery); or (b) go back to R₀ ≈ 220 for everything
  (the polar-orbit accuracy problem of 414 then gets worse, not better; the W solver is needed in either case).
- This is the biggest open risk, ahead of the orbit. It does not invalidate the W/coupling work (419–420): the orbit has to be accurate to ∞ in both options.
