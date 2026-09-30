# 178 — The low-k ring coupling y_b at the R₂ = 100 layout (the new gap from 177 A5) — and what it does to 9/11

Scripts:
- scripts/rc_ring_layout.py → rc_ring_layout.log and rc_ring_layout_scan.log. This is 112's rc_ring machinery with explicit radii: whole-plane Oseen core proxy, Schur-test UPPER bounds of the proxy operators, L²→L². FLOAT, IND.
- rc_ring.log (112, 2026-09-28) for the R₂ ∈ {100, 10³, 10⁴} comparison.

## 1. Finding [IND; mechanism PROVED-form in 112/119/174]: at R₂ = 100, y_b is 10–150, not 1.03
Production layout ρ₀ = 20, S₂ = [20, 24], ρ_a = 28.9, ρ_b = 34.7, S₁ = [37, 50]:

| k | 0 | 1 | 2 | 4 | 8 | 16 | 32 | 56 | 120 |
|---|---|---|---|---|---|---|---|---|---|
| y_b = ‖E_{c→e}‖ (proxy upper bound) | 151 | 134 | 130 | 80 | 29 | 12.2 | 11.5 | 11.5 | 11.5 |

- **Consistency with 112 (same machinery, R₁ = 20):**
  - k = 1, R₂ = 100: a = 114 (equal layout) / 92 (wide);
  - R₂ = 10³: 30 / 38;
  - R₂ = 10⁴: **0.736** / 0.819.
- **138/161 had no upper bound on y at R₂ = 100.**
  - 0.736 is openly 116's (20, 10⁴) value.
  - 1.03 is the 116-F floor at THIS layout, which is a LOWER bound.
  - 138's S4 caveat covered x/P₀ but never y.
  - Meanwhile 112's own rc_ring.log at (20, 100) shows a = 104 / 114 / 85 (equal layout) and 67 / 92 / 73 (wide) at k = 0 / 1 / 2.
- **Mechanism.**
  - Low k: the core's vortical wake crosses S₁ undamped (at k ≤ 2 there is no e^{−kΩd/U}), so [L, χ₁] ∋ (Ū·∇χ₁)u ~ (1.5/ℓ)C̄|u_wake|, on a thin ring (ℓ = 0.30).
  - High k: the potential floor (174-A: 2.36 sharp; the Schur proxy gives 11.5, i.e. ×4.9 pessimism).
- **The Schur bound is an upper bound on a proxy.** At high k it is ×4–5 above the sharp 174-A value. At low k the vortical part is physical (the wake really crosses the ring), so the true value is plausibly O(10–100), not O(1). This needs a direct measurement.

Layout scan (k = 0 / 1 / 2 / 16 / 120):

| layout | y_b |
|---|---|
| S₁ = [37, 50] | 151 / 134 / 130 / 12.2 / 11.5 |
| S₁ = [37, 70] | 58 / 76 / 74 / 6.1 / 5.8 |
| S₁ = [40, 95] | 39 / 58 / 53 / 3.7 / 3.6 |
| ρ_b = 27, S₁ = [29, 70] | 41 / 54 / 54 / 4.5 / 4.2 |

**No layout inside R₂ = 100 brings the low-k y below about 40.**

## 2. Consequence for the budget (161) [IND]
- Route R3 (127): ‖A₃‖_θ ≤ ‖A_c‖ + ‖X̂‖y + ‖X̂‖(1+ρ_R′)/θ, so the band gain grows about linearly in y.
- The R3 loss (138 `best`, d = 0; scripts/r3_loss_y.log; the core band is taken at k = 1) is 0.416 at y = 1.03, 0.0011 at y = 58, and 0.00022 at y = 134. That is **×375–1900 smaller**. x is still the (20, 10⁴) value (138 S4), and the factor inherits that caveat.
- The core-band gain G_core grows ×~20–45, so **161's Y_core shrinks ×~400–2000**: from 2.1e-14 (C_core = 1.7e4) to ~1e-17. That is below what the double-double certified defect can deliver (pol_k16 certified 6.6e-11 sup).
- **161 is UNSUPPORTED at R₂ = 100.** Its y input is a lower bound, and the only available upper bounds (proxy Schur majorants) are 40–150. ×10³ is a proxy-level estimate pending (A).

## 3. Items 9 and 11 in this light
- **G_core lower bound (177 A3 (ii)): now trivially satisfied.** With y_core ≈ 130, G_core ≫ 290, so the k ≥ 120 band is never the G_max band.
- **ζ(k ≥ 120) (177 A3 (i)):**
  - The Dirichlet edge's d-words contribute a term ρ_R·x·y to the ζ MAJORANT. That is 0.2·2.9·11.5 ≈ 6.7 on the proxy, or ≈ 1.4 with the sharp y ≈ 2.4. So **Z ≤ 0.5 at k ≥ 120 is not provable by this route** with a Dirichlet edge. Remedies: the DtN edge (171's m = 1, 2 c_A) or moment bordering (116-B).
  - This is dominated by §2 anyway.
- **So 9 and 11 are subsumed.** They cannot be closed independently of the low-k problem. The layout/parametrix decision in §4 decides them together.

## 4. The decision this forces (architecture; needs the user)
The chain 126 → 127 → 138 → 161 assumed R₂ = 100 is compatible with an O(1) ring coupling. 112 already showed it is not (a ~ 100 at k ≤ 2). Options:
- **(A) Measure first.**
  - A direct (not Schur-majorant) computation of y_b for k ≤ 16 with the real mean-flow core at R_D = 100.
  - Use the FD ψ-ω resolvent of 135 (db_near.py) plus the velocity–pressure commutator on S₁. That is a new script, ~an hour; the runs take minutes.
  - It must include the ψ/pressure commutator, not just the velocity part.
  - If the true y_b is O(1–5), the problem shrinks to a factor ~10–25.
- **(B) Move the edge out: R₂ ≈ 10³–10⁴** (121/112 layouts, y ≈ 0.7–2 at k ≤ 4). Costs ×3–12 per low harmonic (121).
- **(C) Moment bordering (116-B) plus a gapped χ_w.** This handles the potential part but not the vortical wake crossing; 116 says k = 1 is limited by b_loc. Insufficient alone.
- **(D) A wake-aligned (non-radial) ring**, so that the core wake does not cross the commutator support. Allowed by 116-F ("any divergence-free localisation"), but it is new machinery.
- **(E) No ring split at the lowest bands** (k ≤ 2–4, referee): use a whole-domain certified inverse C_k^T on [1, 100] there, so y never enters. Only k ≳ 8 needs the ring, where y ≈ 5–30 (proxy).
- **(F) Remove the wake mode at low k** by bordering or deflation, not only the potential moments (116-B).

**Recommendation: (A) first.** It is cheap and decides between "factor ~10" (tunable) and "factor ~10³" (forces B).

## Status
| item | status |
|---|---|
| New gap (y_b for \|k\| ≤ 56) | **CONFIRMED (IND)**: proxy upper bounds 11.5–151; 138/161 used R₂ = 10⁴ values at R₂ = 100 |
| 161 budget | **UNSUPPORTED at R₂ = 100** (proxy estimate ×~10³) pending (A) |
| 9 / 11 | subsumed: the G_core condition is satisfied; ζ(k ≥ 120) ≤ 0.5 is not provable with a Dirichlet edge (majorant ≥ 1.4 even with the sharp y); decided by §4 |

## Referee (2026-09-29)
- (a) AMEND: history corrected (1.03 is a floor at this layout).
- (b) ACCEPT.
- (c) AMEND: logged (r3_loss_y.log); the x caveat is stated.
- (d) REJECT "≳/fails", now reworded as a majorant.
- (e) AMEND: options E and F added; (A) must include the ψ/pressure commutator.
- (f) REJECT VOID, now UNSUPPORTED.
- All applied.
