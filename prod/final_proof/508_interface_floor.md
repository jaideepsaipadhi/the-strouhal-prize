# 508 — The gal↔W interface mismatch is angular truncation of the wake trace

## Coupling-loop record (Re=50, gal size 6,10,128,10,G8:2:24:3:48:4,Z8.0:96, R=100)

| orbit | g used | Ω | Cd | ‖g(W)−g‖ (used entries) |
|---|---|---|---|---|
| Lc2 | g₂ (plain Picard) | 0.3829440 | – | 5.17e-2 |
| Ls1 | g* (secant along v, μ≈+3.26) | 0.3831664 | 1.405229 | 3.04e-3 |
| Ls2 | g** (g* + complement Picard) | 0.3831508 | 1.405199 | 3.09e-3 |
| Ls3 | g*** (3-point secant) | 0.3831611 | 1.405214 | 1.51e-3 |
| Ls4 | g⁽⁴⁾ (3-point secant) | 0.3831621 | 1.405218 | 1.19e-3 |
| Ls5 | g⁽⁵⁾ (regularised 4-point Anderson) | 0.3831607 | 1.405215 | 1.47e-3 |

The plain Picard step on the complement of v flipped the sign of the mismatch,
so a second eigenvalue near −1 sits in the same k=1 row-A data. Later passes
stall at about 1.2e-3 to 1.5e-3. The four Ω values from Ls3 to Ls5 span
1.4e-6. Ω changes by 2e-3 to 7e-3 per unit change in g.

## Solver noise is ruled out

The W stopping tolerances are |dSrc| ≈ 2e-9 and street NK |F| < 1e-11.
The gal stopping tolerance is |R| ≈ 2e-6. Neither can produce a defect of 1e-3.

## Correction (same day)

The tail-sum argument below is wrong. couple.py samples the trace with
NTT = 4M+4 and keeps only |m| ≤ M, so g and g(W) are both band-limited to
|m| ≤ 128 and modes past the cutoff cannot enter F. F has a flat spectrum up
to the cutoff: k=1 max |coefficient| is 7.5e-5, 9.1e-5, 5.6e-5, 5.1e-5 and
3.6e-5 in the bands 1–16, 17–48, 49–80, 81–112 and 113–128. In physical
space that is a band-limited spike at the wake crossing. So the disagreement
is inside the resolved band.

Working hypothesis (not proven): gal's angular truncation of the wake near
r ≈ 40–100 feeds back nonlinearly into its resolved high-m modes. W inherits
gal's field through the nudging zone and then evolves the wake at full
resolution, so near the cutoff the two disagree within |m| ≤ M. The
1.4e-2 matching the tail sum is a coincidence of scale.

How to test it: compare gal's own off-node residual restricted to the wake
sector at r ∈ [80, 100] against the 3e-5 average. If gal is under-resolved
there, its residual is large there too. Raising M to about 160 or more would
settle it, but that exceeds the 7.4G memory cap.

## Mechanism (original argument, superseded by the correction above)

Map the defect F = g(W) − g at g⁽⁴⁾ back to (t, θ) on r = R.

- In the wake sector (θ within about ±15° of 0) the defect is 1.2e-2, with g ≈ 13 (relative size 9e-4).
- Outside that sector it is at most 3.3e-4, and at most 1.8e-4 away from the wake.

The angular spectrum of W's trace has not decayed by the gal cutoff M=128:

| k | m=112 | m=128 |
|---|---|---|
| 0 | 1.9e-3 | 5.6e-4 |
| 1 | 5.5e-4 | 1.6e-4 |

At |m| ≤ 128 the k=0 coefficients fall by a factor of about 0.93 per unit m.
Summed geometrically past m=128, the tail is about 1.4e-2 at θ=0, which is
the observed defect. The wake half-width at x=100 is about √(4x/Re) ≈ 2.8.
That is about 1.6° of arc, so resolving it needs M of several hundred.

So the stalled mismatch comes from gal's interface basis. Gal cannot
represent W's wake trace at M=128. No choice of g removes this part, and the
loop has converged to the best g in the truncated basis. Ω stays insensitive
to this part (the 1.4e-6 spread) because it is high-m and confined to the
wake sector.

## Consequences

1. For Y, the defect is a boundary-trace residual concentrated at the wake
   crossing (sup about 1.2e-2 there, about 1.5e-4 elsewhere). It is the
   dominant interface term, not an iteration error.
2. To remove it: raise the interface angular resolution (M ≥ 256 on the
   last ring), or put the outer interface where the wake is wider relative
   to the arc. Alternatively, let W own the wake-sector trace (shift the
   matching to θ outside ±15°) and require gal to match only the smooth part.
3. Working value until then: Ω = 0.383161 ± ~2e-6, St = 0.121964,
   Cd = 1.40522 ± 1e-5.

## Test result: gal's own residual confirms it (yest.py on Ls4, NTH 768, NTT 44, NG 2)

| r range | m-tail (\|m\| > 128) | k-tail | in-band radial Y |
|---|---|---|---|
| 16–40 | 5.1e-5 | 6.1e-6 | 4.2e-6 |
| 40–80 | 4.2e-4 | 5.0e-7 | (incl.) |
| 80–100 | 6.3e-4 | 1.4e-9 | 1.5e-6 |

In-band, the r_w on r ∈ [80, 100] is only about 1.5× larger in the wake sector than off it (1.7e-5 vs 1.2e-5).
The out-of-band part is a different matter. The m-tail (gal's angular truncation, which is exact per 506) grows outward with the
narrowing wake. **The dominant Y is gal's m-tail for r > 40, at about 6e-4.** The "Y ≈ 3e-5" quoted
earlier was for r < 40 (yest default RMAX=40) and understates the full-domain Y by an order of magnitude. The interface defect at
r = R is the same mechanism seen through the coupling.

## Remedy

Raising M_out to 256 does not fit in 7.4 GB (PC nnz roughly doubles). The structural fix is to **move gal's
outer boundary in to R ≈ 40** and let W own r > 40. W resolves the wake in (s, η) and its overlap already
starts at X0 = 40. At r < 40 gal's m-tail is 5e-5. This needs: DtN/closure tables at R=40 (dtnk0_313,
dtnk_326 builds), couple.py traces at RP=40 (it reads RP from the env already), and W's
lateral/inflow data from the exterior representation on r > 40.

## Attempt: raise M_out in place (R = 100)

- **Memory fits.** M=160 with zone Z16:96 gives PC nnz 6.71e8, peak 5.85 GB. M=144 with Z8:96 gives 6.72e8.
- **Seed residual after prolongation (gal_core.residual, unweighted).** The Ls5 baseline at M=128 is 2.0e-6. Changes from it:

  | change | \|R\| |
  |---|---|
  | zone Z8 → Z16 at M=128 | 7.0e-2 |
  | M=160 (Z8) | 2.1e-1 |
  | M=144 (Z8) | 2.1e-1 |

  At M=144 the old bands stay at about 1e-3 (m ≤ 64: 1.2e-3, 65–96: 7.4e-4, 97–128: 6.2e-4). The new band 129–144 carries 3.75e-1, on radial dofs 55–70 (outer zone, inner elements).
  So the "m-tail" moves into the band, as expected, and is large in raw coefficient norm.
- **Newton cannot absorb it.** With both a zero-padded and a consistent M=160 g, GMRES stalls: rel 0.75 after
  150 iterations at M=160, and 0.82 after 50 at M=144. The Oseen PC does not capture the new high-m modes well enough.
  Untried: M-continuation in small steps, or a PC refresh with the new-mode block treated exactly.
- **Conclusion so far:** raising M in place is memory-feasible but Newton-infeasible with the current PC.
  Moving R to 40 is still the structural option.

## M-continuation 128 → 136: the same stall, and the residual sits at m = 129

- Seed |R| is 0.205 for 8 new modes, about the same as for 16 or 32 new modes. GMRES stalls the same way (rel 0.83 after 50 iterations).
- Residual by |m| at M = 136, with the lift:

  | \|m\| | 126 | 127 | 128 | 129 | 130 | 136 |
  |---|---|---|---|---|---|---|
  | residual | 1.5e-4 | 1.7e-4 | 1.8e-4 | **3.6e-1** | 3.7e-2 | 2.5e-2 |

  By harmonic, the new band carries k = 0: 0.18, k = 1: 0.16, k = 2: 0.13, k = 3: 0.09, decaying in k. Radially it peaks on dofs 58–70.
- **No lift:** the residual peaks at m = 128 and m = 129 (0.22 and 0.30). The spike is not the lift's doing.
- **Extrapolating the spectrum into the new modes**, instead of zero padding, leaves m = 129 at 0.37 and worsens m ≥ 130 (|R| 0.287).
  So R_129 is not set by the seed's value at m = 129. It is forcing from the band edge
  (the |m − m'| ≤ 1 base-flow coupling and the wide-in-m nonlinear couplings acting on the M = 128 solution's edge
  coefficients).
- The PC keeps only |m − m'| ≤ 1 (bm = 1). gal_pc's header records that bm = 0 stalls at rel 0.86 in the far field.
  The stall here looks like the same failure. Correcting R_129 needs the wide-in-m couplings that bm = 1 drops.
- **Implication:** increasing M by any amount puts a band-edge forcing into the system that the bm = 1 PC cannot invert.
  Options are a wider PC band near the edge (bm ≥ 4 on the top modes only), or R → 40.

## R = 40 subdomain test (option 3, first step)

- **Driving data.** g at r = 40 is built from Ls5's own trace (gal + wake lift + base) using the same closure rows (/tmp/g40.py).
  At r = 100 the same constructor reproduces gstar5 to 9e-9.
- **Seed.** Ls5 + lift is LSQ-transferred to the R = 40 basis '6,10,128,10,G8:2:24:3,Z8.0:96' (20 elements; /tmp/xfer40.py),
  with relative fit residual 8e-8. Seed |R| = 4.7e-2, mostly el 0 (k = 0, low m) and el 7–11. Trace rows are at 1e-5.
- **Cost.** No wake lift is needed (the lift starts at x = 41). PC nnz is 1.91e8, build 74 s, rss 2.4 GB. That is about a third of the
  R = 100 problem.
- **Newton** (|R| by iteration): 4.7e-2 → 3.2e-3 → 9.5e-5 → 2.7e-6. Final Ω = 0.3831619 and Cd = 1.405214, against Ls5's
  0.3831607 and 1.405215. Ω agrees to 1.2e-6. The restriction is consistent.
- **Y on the R = 40 orbit** (yest, NTH 768, NTT 44, NG 2): m-tail 4.0e-5, k-tail 6.2e-6, radial 3e-7, **Y ≈ 4.1e-5**.
  The R = 100 domain gives about 6.4e-4, so this is 15× smaller.
- **Consequences.** gal at R = 40 has memory to spare. M = 192–256 is within reach, if the band-edge PC stall can be avoided.
  W must then own r > 40. Its overlap and nudging, now on x ∈ [40, 60] from the R = 100 gal, has to come from the
  R = 40 gal (x ≤ 40) and from W's own field. That is the remaining plumbing.

## Coupling W to the R = 40 gal: first passes (Nov 25)

Code changes:
- **couple.py, WPREV with a different origin.** WPREV's own origin X0P = XE_prev[0] is used for its s-coordinate and phase.
  Before this, a moved X0W gave NaN street sources.
- **couple.py, keepP.** gal's vortex sources are kept where WPREV has no coverage (x < X0P).
- **couple.py, TRDUMP.** Optional dump of the ext and gal ψ traces in θ.
- **w_s3.py, WARM across a moved origin.** The s-shift is ln(X0new/X0old), and demodulated keys get e^{-ikC} with
  C = ∫_{X0new}^{X0old} κ₁. Upstream domains copy the old inflow column. Limitation: each new domain must still lie inside
  one old domain. Dropping XE=50 broke that and gave NaN, discovered only after 2 h.
- **Memory.** Three extra W domains OOM at 7.4 GB (5 street LUs at 0.38 GB plus NK). KW = 5 or no extra domains fits.

Runs. All are compared with gal's own r = 40 data g40, whose norm is 1.16.

| configuration | W converged | ‖g(W) − g40‖ | ψ trace ext − gal, k=1 |
|---|---|---|---|
| X0W = 24, nudge 24–34, KW = 5, cold + warm, 13 outer | \|dSrc\| 4.7e-7 | 1.88 | 0.30 in strip, 0.12 off strip |
| X0W = 38, pure inflow (no nudge), cold, 5 outer | \|dSrc\| 1.3e-4 | 1.94 | 0.24 in strip, 0.22 off strip |

The mismatch is the same size whether W starts 16 units or 2 units upstream of r = 40, and it is
as large off the strip as in it. So the error is not in W's solution. It is in the exterior trace construction at
RP = 40: off-strip ψ_ext = BS(sources) + H, with H fitted on circles r = 16, 30. W's lateral data uses the same
ψ_ext. The H fit reports interior-type d_m (|d_m| RP^|m| = 0.07), and the angular profile of the mismatch decays like
1/θ away from θ = 0, which is a k = 0 log/flux jump at the strip edge. The BS + H representation was built and
validated for RP = 100 with circles at 25 and 45. At RP = 40 it is not valid as written. The next step is to
re-derive the exterior representation for a small RP before running more passes.

## R = 40 coupling: bug found, the mismatch shrinks, and the loop is near-neutral (Nov 25, later)

- **Bug: the lift was counted twice.** The W environment inherited GAL_WAKELIFT_FINE. sample() in w_s1 adds the fine lift
  field, but the R = 40 orbit already contains the lift (folded in by xfer40). So every couple sample was off by the lift:
  nudge, inflow, lateral data and the H fit. This was the k = 0, m = ±1 trace error of 0.15–0.2 and the k = 1 strip error
  of 0.3. It is correct at R = 100, where the lift is not in the state. Fixed by dropping GAL_WAKELIFT_FINE for R = 40 runs.
- **Exterior fit (couple.py, new options).**
  - HMODE=c: exterior-only H, least squares over RHS circles.
  - HD=1: keep the r^|m| term for |m| ≤ 1, the uniform stream.
  - Best setting: RHS=30,35,40 with HD=1.
- **Mismatch with gal's own data at r = 40**, after re-running W (X0W = 38, pure inflow):

  | | ‖g(W) − g40‖ | ψ trace error, k0 | ψ trace error, k1 |
  |---|---|---|---|
  | before the fix | 1.9 | | |
  | after the fix | **0.128** | 1.8e-2 strip, 6e-3 off strip | 7e-3 strip, 2e-4 off strip |

- **Pass 1, gal at R = 40 with this g.** Newton converged, |R| = 2e-6. Ω = 0.3843635 and Cd = 1.407589, a shift of
  +1.2e-3 from 0.3831619.
- **Pass 2.** W was solved against that orbit. Next-mismatch / previous-mismatch = 0.880, at cos 0.964 to the previous
  mismatch, so the same direction. It is 70% k = 0, spread over m = 2–32 and localised at the wake crossing.
  Picard contracts at about 0.88. Extrapolated naively, the fixed point would move Ω by about 1e-2. That contradicts the
  R = 100 coupled value (0.383161).
- **Reading.** The disagreement sits in the strip at x ≈ 40, only 2 units downstream of W's inflow. W starts there from
  gal's own profile and then evolves differently from gal over those 2 units. In the near wake (x ≈ 38–40), W's
  thin-wake coordinates and its slaved phase model, calibrated for the far wake (UC0·√(130/x)), are not
  trustworthy. With the interface this close to W's inflow, the coupled fixed point inherits that error. **R = 40
  coupling is blocked on W's validity in the near wake, not on the exterior construction.** The gal-only R = 40
  result, driven by R = 100 data, stands. So does the R = 100 coupled result, Ω = 0.383161 ± ~2e-6.

## Where to put R: the W–gal trade-off measured on the converged R = 100 coupled state (Ls5 / Ws5)

**gal's m-tail residual by radius band** (yest, Ls5): 40–50: 1.1e-4, 50–60: 1.6e-4, 60–70: 2.6e-4, 70–80: 2.7e-4.
Adding bands in quadrature with r < 40 (5.1e-5) gives the cumulative Y_gal(R):

| R | 40 | 50 | 60 | 70 | 80 | 100 |
|---|---|---|---|---|---|---|
| Y_gal(R) | 5e-5 | 1.2e-4 | 2.0e-4 | 3.3e-4 | 4.3e-4 | 6.4e-4 |

**W + exterior vs gal at radius r, in closure-row form.** couple.py now takes TRR, a trace radius separate from gal's R.
g_ext comes from the converged W (Ws5). g_own comes from gal's own trace plus the lift (g40.py).

| r | ‖g_ext − g_own‖ | ‖g_own‖ |
|---|---|---|
| 100 | 1.5e-3 | 1.01 (reproduces the earlier pass-5 figure) |
| 80 | 3.9e-3 | 1.13 |
| 60 | 1.6e-2 | 1.20 |
| 40 | 0.13 | (W re-solved from x = 38; section above) |

gal's own accuracy gets *worse* outward (the m-tail grows), yet the W–gal disagreement shrinks outward. So the
disagreement comes from W, and it decays with distance downstream of W's start. W is inaccurate in the near wake, even
inside its own nudging zone (r = 60 sits at the end of x ∈ [40, 60]). Moving R inward trades a slowly growing gal error
for a fast-growing interface defect: ×10 from 100 to 60, against Y_gal ×3. **R ≈ 100 is near the optimum for the current W.**
Lowering Y further requires a W that is accurate for x ≈ 40–60: a near-wake-valid phase model and coordinates. Moving the
interface does not help.

(The sample-based TRDUMP comparison is not reliable at R = 100. Under GAL_WAKELIFT_FINE, sample() adds the fine lift, which
differs from gal's tabulated lift trace near r = R. That gives a 0.39 spike at θ ≈ 8–13°, absent in row form. Use row-form comparisons.)

## Correction: W is accurate in the near wake. The inward-growing defect comes from the exterior construction.

Direct node-by-node comparison of W (Ws5) with gal (Ls5 + fine lift) at W's own nodes, max |W − gal|. Each entry is
written as error / max|gal|.

| x | ω_0 | ω_1 | ω_2 | ω_3 | ψ_0 | ψ_1 |
|---|---|---|---|---|---|---|
| 40–50 | 2.6e-5 / 5e-2 | 1.9e-5 / 6e-2 | 1.4e-5 / 2e-2 | 1.0e-5 / 9e-3 | 1.7e-5 | 5.4e-6 / 0.23 |
| 50–60 | 5.5e-5 | 2.8e-5 | 3.1e-5 | 2.6e-5 | 2.8e-5 | 2.0e-5 |
| 60–70 | 5.4e-5 | 3.9e-5 | 4.6e-5 | 3.3e-5 | 3.5e-5 | 6.5e-5 |
| 70–85 | 4.2e-5 | 6.3e-5 | 5.1e-5 | 4.8e-5 | 2.3e-4 | 3.4e-4 |
| 85–99 | 7.0e-5 | 6.9e-5 | 5.8e-5 | 5.6e-5 | 4.7e-4 | 1.2e-3 / 0.14 |

W matches gal to about 1e-5 in the near wake. ψ agreement degrades downstream, which is consistent with gal's growing
m-tail there. **So the previous section's conclusion ("W is inaccurate in the near wake") is wrong.** The row
defect that grows inward (1.5e-3 at r = 100 to 1.6e-2 at r = 60) comes from the exterior construction ψ_ext = BS + H
evaluated at r < RP: gal sources surround the target and H is extrapolated off its fit circles. W is not the cause.

W's slaved phase law κ = −Ω/(1 − UC0√(130/x)) is about 10% off gal's local κ (−0.45 at x = 40, −0.43 at x = 95). This is
harmless, because the residual phase is absorbed smoothly by the demodulated a_k.

**Attempted fix: HMODE=trace** (couple.py). Sources are only the W vorticity at r > RP. H is the exterior harmonic
extension of gal's closure-convention trace minus BS_out, using a one-sided radial stencil on [R, R+1]. At R = 100 this
gives a defect of 1.1e-2, against 1.5e-3 for the legacy mode. Likely cause: BS_out is evaluated on the circle r = R, where
strip sources touch the targets (near-singular log kernel), and that contaminates the fitted c_m. Not adopted. A fix would
fit H off the strip only, or use near-singular quadrature for BS_out.

Consequence for the R = 40 coupling: its blocker is the same exterior construction (lateral data and off-strip trace at
small RP), not W.

## R = 60 architecture works (Nov 25, evening)

**Setup**
- **gal.** R = 60, size '6,10,128,10,G8:2:24:3:48:4,Z8:96' (25 elements, PC nnz 3.06e8). The lift is folded into the state, transferred from Ls5 by xferR.py.
- **W.** Unchanged grid (X0 = 40, XE 40, 50, 60, …), nudged on x ∈ [40, 55] (inside r < 60), KW = 6.
- **Exterior.** HMODE = c, RHS = 45, 52, 60, HD = 1. Lift-fine is dropped (no double count).

**Steps** (ΔΩ is measured from 0.3831607 at R = 100)

| step | Ω | Cd | ΔΩ |
|---|---|---|---|
| gal at R = 60, driven by Ls5's own r = 60 data (g60) | 0.3831632 | 1.405221 | 2.5e-6 |
| W pass 1 → ‖g(W) − g60‖ = **7.1e-4** (‖g60‖ 1.20). This is already below the R = 100 pass-5 floor of 1.5e-3. | | | |
| gal pass 1 | 0.3831532 | 1.405202 | |
| W pass 2: ‖F₁‖ = 3.0e-4, F₁/F₀ = **0.42**, cos 0.25. The loop contracts; no neutral mode, unlike R = 40. | | | |
| gal pass 2 | 0.3831631 | 1.405220 | |

Ω oscillates ±1e-5 while the mismatch shrinks geometrically, so Ω converges to about 0.383159 ± 5e-6.

**Y on the R = 60 coupled orbit** (yest, r < 60): m-tail 1.98e-4, k-tail 6.2e-6, radial 1.7e-6, **Y ≈ 2.0e-4**. At R = 100 it was
about 6.4e-4. Interface defect: 3.0e-4 and falling, against a 1.5e-3 floor at R = 100. So R = 60 beats R = 100 on both counts.

**Why R = 40 failed and R = 60 works.** The lift double count, then an interface only 2 units past W's inflow, which left a
near-neutral loop (0.88). At R = 60, W runs 20 units of nudged overlap before the interface. The exterior fit with
c-only plus the |m| ≤ 1 terms, on circles up to RP, is accurate.

## R = 60 loop closed to ΔΩ ≈ 1e-6

- **Pass 3** (plain Picard) gives Ω = 0.3831550. The mismatch history is 7.1e-4 → 3.0e-4 → 2.8e-4. In the last step F₂ ≈ −0.94 F₁ (cos −0.97),
  the same oscillating mode (λ ≈ −0.94) seen at R = 100.
- **Damped step.** g = g_W2 + F₂ / (1 − λ) with λ = −0.94, essentially the midpoint (/tmp/g60_mid.npz).
  - gal then gives Ω = 0.3831592, Cd = 1.405213.
  - W on that orbit gives a **mismatch of 2.7e-5**, 10× down. gal with W's new data gives Ω = 0.3831581.
- **Fixed-point estimate** along the oscillating mode: Ω* ≈ 0.3831592 + (0.3831581 − 0.3831592)/1.94 = **0.3831586 ± ~1e-6**,
  so St = Ω/π = 0.1219632 and Cd ≈ 1.405212. The R = 100 value (0.383161 ± 2e-6) is consistent within 2.5e-6.
- **State of play at R = 60.** gal Y ≈ 2.0e-4, dominated by the m-tail. The interface mismatch is 2.7e-5. Both are below R = 100 (6.4e-4 and 1.5e-3).

## R = 50 test: it converges, but Ω is biased

Setup: gal '6,10,128,10,G8:2:24:3,Z8:96' (n = 185) at R = 50. W nudged on [40, 46]. Exterior HMODE = c, RHS = 38, 44, 50, HD = 1.

| step | input g | Ω | mismatch at that input |
|---|---|---|---|
| gal driven by Ls5's r = 50 data | g50 | 0.3831589 | 2.25e-3 |
| Picard | g_W1 | 0.3831924 | 1.33e-3 (ratio 0.59, cos −0.66) |
| Anderson-1 | | 0.3831773 | 3.0e-4 |
| Anderson-2 | | 0.3831768 | **9.6e-5** |

The loop converges. Ω settles near **0.383177**, which is **+1.8e-5 off** the R = 60 and R = 100 values
(0.3831586 and 0.383161, which agree to 2.5e-6). With a residual mismatch of 1e-4, the 1.8e-5 offset is a bias,
not unconvergence. The likely cause is the same one as at R = 40, at a smaller scale: the interface sits only 4 units past the
nudge end and 10 past W's inflow. **R ≈ 60 is the inner limit for the current W.** Y_gal(50) would be about 1.2e-4
against 2.0e-4 at R = 60, a gain that the bias outweighs.

## Raising M at R = 60: the PC route

- **Oseen PC (bm = 1) with M = 144.** The band-edge forcing problem is unchanged (above).
- **'coupled' PC mode.** Unsupported with a Z zone token. Without the zone ('6,10,144,10,G8:2:24:3:48:4', 609835 dofs), assembly with
  GAL_PC_MODE=coupled and BM=1 takes about 15 min per k-block (gal_jac.block einsum). It had reached k = 2 of 0..10 after 45 min, so about 3.5 h per
  PC build before any GMRES. Stopped as infeasible.
- **Where the m-tail actually lives at R = 60.** r 40–60 carries about 1.9e-4 of the 2.0e-4. That is the wake region x > 41, which the wake lift
  already covers. The lift table is band-limited to ML = 128 (lift12p_*_m128). A lift resolved to ML ≈ 256 from W's wake-coordinate
  fields would carry the sharp wake content analytically, leaving gal's correction smooth at M = 128. That is a cheaper lever than raising M.

## High-ML lift at R = 60: first measurement

- **Build.** liftbuild.py now takes LIFT_R (it was hardwired to R = 100). The lift is built from W60_5w (the R = 60 coupled W) with ML = 256:
  /tmp/lift60_m256.npz plus _fine, in 5 s.
- **No-resolve test.** The R = 60 orbit R60_4 has its old lift folded into the state. I split it as state = (R60_4 − L₂₅₆ on |m| ≤ 128) + L₂₅₆, with LSQ fit
  residual 2.5e-7, and measured Y with yest (NTH 1536):

  | | m-tail | k-tail | radial / in-band | Y |
  |---|---|---|---|---|
  | baseline (folded lift, M = 128) | 1.98e-4 | 6.2e-6 | 1.7e-6 | 2.00e-4 |
  | explicit ML = 256 lift | **1.35e-4** | 6.2e-6 | 1.33e-5 | 1.48e-4 |

  The in-band part rose because the gal part was not re-solved against the new lift.
- **Reading.** The high-ML lift removes about a third of the m-tail. The rest is not W's resolution. The likely sources are the lift's own
  windows (χ(x) ramp on x = 41–46, σ(η) cut on |η| = 5–7.5) and the gal-part × lift products. Re-solving the coupled loop with the
  lift would bring Y to about 1.4e-4 at best, a 1.4× gain for a full re-plumb (lift-aware W coupling, closure traces with lift).
  Not pursued yet. Smoothing or widening the lift windows is the cheaper next probe.
- **Window probe.** LIFT_CW = 12 (χ ramp over x = 41–53), LIFT_SA/SB = 3.5/7.9 (σ ramp) gives m-tail 1.32e-4 and Y 1.44e-4, against
  1.35e-4 and 1.48e-4 with the default windows. **The windows are not the cause.** About 1.3e-4 of m-tail survives an ML = 256 lift
  with smooth windows. That is the M = 128 truncation of the non-lift part (gal × gal and gal × lift products) in r ≈ 40–60.
  Reducing it further needs M > 128 for the gal part, which is blocked by the PC (see above), or moving more of the field into W,
  which is equivalent to a smaller R and biases Ω (R = 50 section). **Practical floor with current tools: Y ≈ 1.3–1.5e-4**, against
  2.0e-4 without the lift.

## R = 60 makes the radial Y quadrature exact

At R = 60 the lift is folded into gal's polynomial state, so r_ω has no tabulated (liftlib) component. Per element, r^p r_ω is then a polynomial in r
times trigonometric polynomials, and Gauss quadrature of sufficient order is exact. The open radial item of doc 506 needed the exact
Biot–Savart or polynomial lift. It is **dissolved by the R = 60 architecture**.

R60_4 orbit, r < 60, NTH 768, NTT 44:

| NG | radial Y |
|---|---|
| 6 | 1.78e-6 (under-integrated) |
| 12 | **2.83e-6** |
| 16 | **2.83e-6** (identical to all printed digits) |

The tails (m-tail 1.99e-4, k-tail 6.2e-6) are exact trigonometric-polynomial norms (doc 506). So every quadrature in Y at
R = 60 is now exact. **Y(R = 60) = 2.0e-4, with no quadrature caveat.** What remains non-rigorous in Y is the dual-norm weighting, not the numbers.
