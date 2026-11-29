# 600 — ‖Ψ^k x‖ to k=7: 1, .965, 1.027, .984, .928, .922, .757, .806. The decay is slow (≈0.95–0.97 per period), and the energy piles up at the disc interface instead of leaving.

| k | ‖Ψ^k x‖/‖x‖ | r-centroid | share 1–5 / 5–15 / 15–30 / 30–48 |
|---|---|---|---|
| 0 | 1.000 | 23.2 | .02 .28 .40 .30 |
| 1 | 0.965 | 22.4 | .02 .28 .42 .28 |
| 2 | 1.027 | 24.4 | .02 .25 .34 .39 |
| 3 | 0.984 | 22.3 | .02 .29 .42 .27 |
| 4 | 0.928 | 22.8 | .02 .27 .45 .27 |
| 5 | 0.922 | 28.2 | .01 .12 .37 .50 |
| 6 | 0.757 | 28.6 | .01 .15 .33 .52 |
| 7 | 0.806 | 30.3 | .01 .15 .20 .64 |

## What this rules in and out
1. **Not pure residence (598).** For 4 periods the pattern is reproduced in place, with the centroid fixed near r≈23. Then it drifts outward, but at about 2 radii per period, not the ~14 expected from free advection.
2. **Not the Stuart–Landau amplitude mode alone.** μ_a ≈ 0.86 is predicted near threshold, but the observed rate is 0.95–0.97 per period with a non-monotone (complex-pair) wobble.
3. **The energy accumulates at 30<r<48**, reaching 64% by k=7. A disturbance that physically leaves through r=48 should not pile up just inside it. This is the same band as the converged spurious Ψ eigenpairs of 596/597. The most likely cause is **partial reflection at the disc–exterior interface** in the PERX coupling: the DtN rows A/B plus the mean-free periodic history (KH=180).

## Consequence for b
Taking this direction as representative, Lemma 598 with N=7 and ε≈0.81 gives b ≲ 6.6/0.19 ≈ 35. That is finite but large. If the slow tail is an interface artefact, it inflates b without being physics, so the fix belongs in the coupling and not in the estimate.

## Next (mechanism first)
- Reflection test: send a single outgoing wake packet (supported at r≈40, m=1) through one Ψ application. Measure the energy that comes back inside versus the energy transmitted to the strip or exterior. A clean exterior should return under 5%.
- If reflection is confirmed, check whether it is the mean-free history modification. That modification removes the per-period mean emission, which cannot be right for a non-zero-circulation transient packet; compare with an EMS without mean removal over a finite KH. Also check the Oseen-row DtN at the frequencies off the shedding harmonics.
