# 770 — Switching the m = 0 forcing off removes the instability and the phase mode together

Inline E with NOF=1 (1-D u_θ solver driven only by viscosity and the Kelvin boundary value). Arnoldi, 60 matvecs:

| multiplier | modulus | cos with ẏ |
|---|---|---|
| 0.918 ± 0.287i | 0.9621 | 0.25 / 0.21 |
| 0.620 ± 0.683i | 0.9224 | 0.15 |
| 0.072 ± 0.876i | 0.8787 | 0.08 |
| 0.8534 (real) | 0.8534 | 0.03 |
| −0.744 ± 0.136i | 0.7567 | 0.14 |

No mode above 1, but **no mode near 1 either**. The real mode that carried the phase (0.9956 in 767) is gone. The
largest overlap with ẏ is 0.25, spread over a complex pair.

Reading. The m = 0 pivot needs the forcing for the time shift to be a solution: the orbit's m = 0 edge data moves
with the m = 0 projection of the coupling terms, and without F the pivot cannot follow it. But the F path as
wired (forcing integrated in a separate 1-D profile, then the whole profile fitted into the pivot) also closes a
loop with gain above 1 at ≈ 0.28Ω. So the F path is *necessary and wrongly gained*. That is consistent with
582's finding that the m = 0 edge value is hypersensitive and that interior identities admit a family of fixed points.

Summary of the m = 0 closure variants:

| variant | phase multiplier | spurious modes |
|---|---|---|
| lagged (744) | 0.957 | 1.676 pair |
| inline F (767) | 0.9956 | 1.218 pair |
| inline F, predictor–corrector (768) | n/a | ≈ 1.29 pair |
| inline F, no Kelvin (767b) | 1.027 | 1.212 pair |
| inline, no F (770) | none | none |

Hypothesis for the fix. The pivot should receive only the **boundary** information the interior lacks, namely
u_θ(R) and its rate, not a fit of a whole separately-forced profile, which duplicates the interior m = 0 dynamics
the disc already integrates. Concretely: take A0 from the 1-D solution's value and slope at R only (P_fit restricted
to the outer element), or make the 1-D solver *be* the disc's m = 0 block, with one m = 0 dynamics instead of two.

Next: variant A0 = edge-local fit (outer element only), measured on the same two diagnostics: phase multiplier,
and the largest modulus among the remaining modes.

## 771 — Edge-value pivot (EDGEV=1) is violently unstable
Variant: at each step the m = 0 pivot is chosen so that the disc's u_θ = −ψ_r at the outermost quadrature radius
equals the 1-D/Kelvin value there, using the current (one-step-lagged) other coefficients. Arnoldi gives
multipliers of order 1e141. Imposing a Dirichlet-type edge value through the slope pivot with an explicit lag is a
numerically unstable boundary treatment, so the variant is dead as posed. An edge-value closure would have to
enter implicitly: an affine row inside the disc solve (the GBC row of 568), not a pivot overwrite between steps.
