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

## First R = 36 coupling attempt
- **Seed** (xfer36.py). R60_4 restricted to R = 36, size '6,10,128,10,G8:2:24:3,Z8:96' (145 radial dofs). The LSQ fit is exact, 1.8e-15.
- **Own-trace closure** (g36.py). gal at R = 36 with its own trace data converges at once, |R| = 2.9e-6, Ω unchanged.
- **W** (w36.py). X0 = 25, nudge on [25, 33], 14 domain edges (15 or 17 edges are OOM-killed at the 7 GB cap), cold start (warm-start across re-cut domains gives NaN, as in 508).
  It took 1787 s. The outer iterations converge: |dSrc| 2.7e-3 → 5.6e-5.
- **Exterior construction / closure mismatch** (post stage, sources from the new W, X0P = 25):

  | | R = 36 | R = 60 (509h) |
  |---|---|---|
  | H-fit "interior-type" residue (should be ~0) | **1.4e-3** | 1.8e-5 |
  | max\|ψ trace gal − ext\|, k = 1 | **8.5e-3** | 1.1e-6 |
  | max\|F_A\| (change in g) | 1.5e-1 of 1.7e-1 | 1.5e-5 |

**Reading.** The R = 36 exterior construction is inconsistent at the 1e-2 level, so the coupling cannot be iterated yet. The H-fit diagnostic says the trace on the fitting circles
r = 30–36 carries "interior-type" harmonic content, r^{+|m|}, i.e. it is driven by vorticity *outside* the circles that is not among the BS sources. Two candidates:
- **(a) W's lateral strip is too narrow at x ≈ 25–40.** |η| ≤ 8 in parabolic coordinates. Close to the body the wake is broad relative to √(νx), so vorticity beyond the strip is missing from W's sources.
- **(b) Double counting or omission in couple.py's source split** when the fitting circles sit inside W's x-range. At R = 60 the circles at 45–60 were also inside W's range, but the wake there
  is narrow.

**Next:**
1. Measure gal's |ω| outside W's strip at x ∈ [25, 40], which checks (a). If it is significant, widen EM or start X0 later, for example X0 = 30 with R = 40.
2. Otherwise audit couple.py's source assembly for the overlap.

**Check (a): killed.** gal's |ω| outside W's strip |y| ≤ 8√(νx) is tiny:

| x | max\|ω\| inside | max\|ω\| outside | ∫\|ω\| outside / total |
|---|---|---|---|
| 25 | 0.29 | 2.4e-5 | 1.5e-4 |
| 30 | 0.25 | 2.7e-5 | 1.8e-4 |
| 34 | 0.22 | 3.9e-5 | 7e-5 |

That is far too small to produce a trace mismatch of 8.5e-3. **So the inconsistency is (b): couple.py's source and exterior assembly when the fitting circles and the interface sit inside
W's x-range near the body.** This needs an audit of couple.py's prep/post (BS_srcs, which vorticity it takes from gal vs W on the overlap, and the H-fit circles), and that is the next item.

## Audit result: the cause is W's s-resolution near the body, not couple.py
W vs gal time-mean vorticity on the overlap inside the disc (W nodes with r < 36):

| W domain edges near the body | x 25–28 | 28–33 | 33–36 |
|---|---|---|---|
| 25, 36, 60, … (one domain over 25–36) | 1.3e-3 | 2.2e-3 | 3.2e-3 |
| **25, 30, 36, 44, 52, 60, …** (far domains merged: 295, 559, 1057, 2000) | **4.0e-5** | **5.9e-5** | **7.6e-5** |

max|ω_gal| is 0.06–0.10. The near wake varies fast in s = ln x at x ≈ 25–36. One Chebyshev domain of 17 nodes over [25, 36] was under-resolved, at 2–5% relative.
couple.py's source split is fine.

Post stage with the refined W (W36_3), as the R = 36 closure:

| | R = 36, coarse W | **R = 36, refined W** | R = 60 (509h) |
|---|---|---|---|
| H-fit interior residue | 1.4e-3 | **1.0e-4** | 1.8e-5 |
| max\|ψ trace gal − ext\| (k = 0 / 1) | 1.6e-3 / 8.5e-3 | **1.0e-4 / 1.0e-4** | ~1e-6 |
| max\|F_A\| | 1.5e-1 | **8.7e-4** | 1.5e-5 |

The mismatch is down 80× and the coupling is now iterable, but it is still about 60× above R = 60, set by W's accuracy at x ≈ 25–36: 6e-5 absolute against R = 60's ~1e-5 at x ≈ 40.
W is memory-capped at 14 domain edges (7 GB). So more near-body resolution has to come from trading far domains, or from higher ND only in the first two domains.

## Next
1. Iterate the R = 36 coupling: secant on g, with gal Newton at R = 36 taking about 8 min, and W warm-started (same grid now) at about 20 min.
2. Measure Ω*, and Y₀ via the 520 forced response on r ≤ 36 plus W's own residual. The expectation from 520 is about 6.5e-5 on gal's part.
3. If F stalls near 1e-4, refine W's first domains: per-domain ND is not supported yet, so it needs a small change to w_s3.

## R = 36 coupled iteration
| step | g | max\|F_A\| | Ω (gal, R = 36) |
|---|---|---|---|
| 0 | own trace | — | 0.3831592 |
| W pass 1 (refined W, W36_3/4) | → F₁ | 8.7e-4 | |
| gal at g₀ + F₁/2 | | | 0.3831436 |
| W pass 2 (W36_5, warm) | → F₂ | 5.8e-4 | |
| **gal at secant g₀ + F₁/3.19** | | | **0.3831496** |

- F₂ = −0.59 F₁ + 34% perpendicular, so the oscillating mode is at **λ ≈ −2.2**, as at R = 60 with the lift (509h). The secant factor along F₁ is 1/(1 − λ) ≈ 1/3.19.
- **The interface mismatch is now 4e-5 to 7e-5** in the ψ trace (k = 0, 1), against 1e-6 at R = 60.
- **Ω disagrees with R = 60 by −9.2e-6**: 0.3831496 vs 0.3831588 ± 1e-6. This is the same kind of interface bias as R = 50 (+1.8e-5, 508), here with the opposite sign.
  Both the R = 50 and R = 36 runs move the interface into the region where **W's near-body accuracy** is the limit: 6e-5 absolute vorticity mismatch at x = 25–36 (above), against about 1e-5 at x ≈ 40–55.
  dΩ/dg is large: Ω moved 1.6e-5 for half of F₁. So W's own error of about 1e-4 in the trace translates to Ω errors of about 1e-5. **R = 60 remains the reference for Ω.**

**Reading for option 2.** A smaller R does cut the Gibbs residual inside gal, by about 9× (520). But the W side then has to be accurate in the near wake x ≈ 25–40 at the 1e-6 level to keep Ω and the interface
consistent, and W is memory-capped. W's near-body s-resolution now plays the role M plays in gal: both are capped by the 7 GB memory limit. Next steps, in order:
1. A W pass at the secant g, to confirm convergence (F₃), and Y₀ on gal's part at R = 36.
2. Per-domain ND in w_s3, so the first two domains can be refined without new edges, which costs memory only where needed. Then repeat until Ω(R = 36) stops moving, and see whether it approaches 0.3831588.

## Per-domain W refinement (NDLIST) and the R = 36 Ω
- w_s3 now takes **NDLIST**, a list of per-domain node counts, passed through prep as well. Adding nodes near the body without removing any elsewhere is OOM-killed (12382 s-nodes, 7 GB).
  The balanced version that runs uses 22, 22, 18 near the body and 12–16 far out; it took 723 s.
- **Overlap accuracy against gal (R36_2), time-mean vorticity:**

  | W | x 25–28 | 28–33 | 33–36 |
  |---|---|---|---|
  | W36_5 (17 nodes per domain) | 2.2e-5 | 2.0e-5 | 2.4e-5 |
  | W36_6 (NDLIST) | 2.9e-5 | 4.7e-5 | 5.4e-5 |

  **Refining W did not reduce the W–gal difference.** It is about 2–5e-5 either way, so near the body it is no longer W's s-resolution. Either gal near its own outer boundary (r ≈ 30–36) or the
  W inflow/nudging model sets it. The exterior construction improved slightly: H-fit residue 5.2e-5, ψ trace mismatch 2.3e-5 / 4.1e-5 (k = 0 / 1).
- **Coupling residual at the secant g:** F₃ = −0.26 F₁ + 34% perpendicular, with |F₃| = 2.3e-4. The W grid changed between passes, so the λ estimates are inconsistent (−2.2 vs −3.0).
  The fixed point along F₁ lies at α* ≈ 0.25–0.31.
- **Ω(α) is linear in the data, about −3.1e-5 per unit α,** which gives **Ω*(R = 36) ≈ 0.38315 ± 1e-6, robustly about 8e-6 below Ω*(R = 60) = 0.3831588 ± 1e-6.**

**Status.** The R = 36 and R = 60 couplings disagree on Ω by about 8σ of their individual spreads. One interface placement carries a systematic error of order 1e-5. Candidates:
- R = 36: W's inflow and nudging model at x = 25–33, or gal near its boundary.
- R = 60: gal's Gibbs ringing at r ≈ 40–60, which 520–521 identified, could itself bias Ω.

**Next decisive test: a third interface radius, R = 48,** with W from X0 = 36. If Ω(48) lies on a smooth curve between Ω(36) and Ω(60), the trend gives the R → interface-error-free extrapolation.
If it sides with one of them, that one is right.

## Tie-breaker: R = 48 (W from X0 = 36, nudge 36–44, RHS circles 42/45/48, 13 W edges, cold start 1093 s)
| quantity | R = 36 | **R = 48** | R = 60 |
|---|---|---|---|
| gal own-trace solve | 2.9e-6 | 2.0e-6 | — |
| H-fit interior residue | 5.2e-5 | **1.8e-5** | 1.8e-5 |
| max\|ψ trace gal − ext\| (k = 0/1) | 2.3e-5 / 4.1e-5 | **1.5e-5 / 1.5e-5** | ~1e-6 |
| max\|F_A\| first pass | 8.7e-4 | **4.3e-5** | 1.5e-5 |
| Ω* | ≈ 0.38315 | **0.3831585** (secant, ±3e-7 from the λ range −2…−3) | 0.3831588 ± 1e-6 |
| forced-response Y₀ proxy, sup_t ‖v‖_{L²}, r ≤ R | (6.5e-5 on r ≤ 36, from the R60 orbit) | **2.6e-4** | 5.9e-4 |

**Verdict.** R = 48 agrees with R = 60 on Ω to 3e-7. **R = 36 is the outlier.** Its interface sits in the near wake, where W's inflow/nudging at x = 25–33 is not accurate enough, so its Ω bias
of about −8e-6 is an artefact. **Ω* = 0.3831586 ± 1e-6 stands, now confirmed by two interface radii.**

**Option-2 trade-off, quantified.** Moving the interface inward lowers gal's Gibbs-driven Y₀, from 5.9e-4 at R = 60 to 2.6e-4 at R = 48, about 1/R² or faster. But below R ≈ 45 the W-side
interface accuracy degrades quickly. **R = 48 is the sweet spot with current tools: Y₀ ≈ 2.6e-4 (L²), a factor of 2.3 better than R = 60, with the interface still clean (F at 4e-5).**
Against the NK requirement of about 1e-4 (b = 300) to 6e-4 (b = 50), R = 48 passes at b ≲ 120. Getting further needs a sharper b, which is the certificate side's job, or W's near-wake accuracy at
x ≈ 30–40 improved, for its inflow model rather than its resolution.
