# 521 — Option 2 (move the gal/W interface inward): the upstream residual is Gibbs ringing of the truncated wake

## Mechanism (pinned)
gal's time-mean vorticity |ω_{k=0}| on circles (R60_4):

| r | wake \|θ\| < 17° | lateral 40–120° | upstream > 150° |
|---|---|---|---|
| 20 | 1.4e-1 | 7.4e-8 | 2.7e-7 |
| 40 | 5.1e-2 | 1.0e-6 | 1.2e-5 |
| 50 | 4.1e-2 | 6.7e-6 | **4.6e-5** |

The true upstream vorticity is exponentially small, e^{−Ux/ν} type. The upstream values are the **Gibbs ringing of the wake's angular profile truncated at |m| = 128**. The wake's angular width shrinks
like 1/r, so the ringing grows with r: at r = 50 it is 1e-3 of the wake peak. The free stream advects the ringing, and the products' out-of-band part all round the circle is exactly the 520 tail
forcing, of which 78% is lateral or upstream. **So Y₀ is set by how sharp the wake is in θ at the outer edge of gal's disc.**

## Why "W covers the annulus" is not available, and what option 2 actually means
W lives in the wake strip x ≥ X0, |η| ≤ 8 (parabolic wake coordinates). It cannot carry the upstream or lateral annulus. But it does not need to: those regions are smooth. The
ringing there comes from the wake's sharpness *inside gal's disc*. So option 2 means **a smaller gal radius R**. Then:
- the wake at r ≤ R is broader in θ, by a factor of R₆₀/R, so the ringing and tail drop sharply;
- the wake beyond R is carried by W (wake-resolved);
- the smooth exterior beyond R, upstream and lateral, is carried by the exterior construction (BS of the sources + harmonic H), which is smooth by construction.

Evidence it pays: on the same orbit, the forced response restricted to r ≤ 36 is **6.5e-5**, against 5.9e-4 on r ≤ 60. That is a 9× drop, consistent with the ringing scaling.

## Prior failures at smaller R (508) and what they need
- **R = 50 converged, but Ω was +1.8e-5 off.** The bias came from the interface sitting where W's own inflow data are imperfect.
- **R = 40 failed.** The lift was double-counted, and the interface sat 2 units past W's inflow, X0 = 40 > R − 2.

**Requirement:** W's domain must start well upstream of the interface, at X0 ≈ R − 10. W's inflow condition at X0 then has to be consistent with gal's field there, and the
nudging window [X0, X0 + 15] has to sit inside gal's disc.

## Plan
1. **W setup.** X0 = 25, nudge on [25, 35], interface R = 36 (gal nodes include 36), no lift (folded state), HMODE = c, HD = 1, RHS on circles 30/33/36.
2. **Coupled loop.** Secant/Anderson on g with λ ≈ −2 expected (509h).
3. **Measure** Y (509 machinery) and Y₀ (520 forced response) at R = 36, and Ω* against 0.3831586.

Cost: each W pass ≈ 25 min, gal at R = 36 ≈ 10 min per Newton solve (smaller than R = 60), 3–4 passes in total, so about 2–3 h.
