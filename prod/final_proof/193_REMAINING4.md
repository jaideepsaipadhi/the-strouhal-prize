# 193 — The four items left open by 192

## 1. S7: border rows vs S_m (the gradient-kernel invariance) — CLOSED
Data space: Ŷ × ℂ^b (field data y plus the b scalar border rows: phase, drag/Ω). Kernel of the Ŷ seminorm under the v30 stream partition:
K = {(∇q, 0): q single-valued} (Π_i∇q = 0 since ψ_{∇q} = 0; the ∇θ circulation mode is excluded by Y's definition, 105 v30). For
(∇q, 0) ∈ K: A(∇q, 0) = 0 (C and X act on Π_i∇q = 0; the δΩ/ζ column is driven by δΩ(Π₁∇q) = 0), so E(∇q, 0) = DF(x̄)·0 − (∇q, 0)
= −(∇q, 0) ∈ K — in particular the border-row output of DF(x̄)A(∇q,0) is 0. Hence E(K) ⊂ K, so S_m = Σ_{j<m}(−E)^j and A_m = AS_m are
well defined on the quotient, and A_m(K) = A S_m(K) ⊂ A(K) = 0. Border rows need not "commute" with anything: invariance of K under E
is all 116-1's quotient step uses. **S7 CLOSED.**

## 2. Stein–Weiss cross terms — CLOSED under the hybrid design (IND sup)
- **Wake-admissible norm on v (192 referee):** in the hybrid design (187/189) the k = 0 perturbation v lives on the bounded inner region
  [1, R₀] (R₀ = 200) in L², and beyond R₀ in group A's similarity norm, where the Oseenlet-advection cross terms are group A's own
  (linear OU coupling, subcritical in the anisotropic norm; rounds A2). So the weighted cross-term bound is only needed on r ≤ R₀, where
  v ∈ L² is legitimate: ‖f‖_{Y^{(0)}_{1/2}(r≤R₀)} ≤ 1.6963 · 2 · sup_{1≤r≤R₀} r^{1/2}|E| · ‖v‖_{L²(r≤R₀)}.
- **sup r^{1/2}|E| incl. the near field:** exact 2-D Oseenlet u = D[e₁g − ∇ln r/2π − ν∇g], g = (1/2πν)e^{x/2ν}K₀(r/2ν) (from
  û = D(e₁ − ξξ₁/|ξ|²)/(iξ₁ + ν|ξ|²)), ν = 2/65, D = 1.55 (C_d, radius 1): on 1 ≤ r ≤ 200 (1500 × 4001 grid, scaled Bessel k0e/k1e)
  sup r^{1/2}|u| = 2.2650 (r = 1), 2.3278 (2), 2.3861 (5), 2.4385 (20), 2.4682 (100), **2.4753 (200, θ = 0)**, increasing to
  A = D/√(4πν) = 2.4927 from below. So **sup r^{1/2}|E| ≤ A = 2.4927** (near field smaller; IND grid, closed-form asymptote).
- **Cross-term constant: 2 · 1.6963 · 2.4927 = 8.457** (per unit ‖v‖_{L²(r≤R₀)}). **CLOSED (IND sup; D from the orbit's C_d).**

## 3. 119-U / high-k resolution — MERGED into items 9/11
k = 120 grid refinement gives ‖E‖ = 0.0079 / 0.0127 / 0.0141 (N96/192/384), geometric → ≈0.015, but the Stokes layer √(ν/kΩ) ≈ 0.024 at
the cut rings is below the radial spacing (hx·r ≈ 0.3 at r = 20 even at N384); a locally refined grid would need ~10⁴ radial points
(≈3.5M unknowns) — not a local job. The rigorous statement needed is the same localized high-k energy estimate as the items-9/11 decay
lemma (compact-stream data ⇒ o(1) ring response). **No longer a separate item: it is part of 9/11.**

## 4. k = 0 σ in the budget — route decision pending data
σ₇(k=0) = 21–24 (unweighted, 184) vs ≈80 (weighted, 188) ⇒ ×11 in the budget. Under the hybrid design the relevant object is the
gluing on the inner region [1, R₀] with the group-A edge, whose inverse grows ~log R₀ (191 referee). The deciding measurement is
loop2 at k = 0 on the R = 200 orbit (GAL_R run in progress) in both norms. **PENDING (data).**

## Referee 193
- §1 ACCEPT; AMEND: also state that E maps Y into Y (DF(x̄)A creates no ∇θ circulation) — separate from K-invariance, needed by the quotient.
- §2 AMEND → **IND + deferred, not CLOSED**: formula and signs verified (partial fractions; rerun reproduces 2.2650…2.4753; continues
  2.4849 at 10³, 2.4902 at 10⁴ < A). Gaps: sup/monotonicity are grid values (not proof); the 2·1.6963 factors need their 188 source line;
  check that the cross-term kernel is u (not ∇u); D from the orbit's C_d; the r > R₀ part rests on group A (not proved here);
  ‖v‖_{L²(r≤R₀)} ~ √log R₀ vs a wake norm must match the hybrid budget's inner norm.
- §3 ACCEPT (flag in 9/11 that it now carries the high-k resolution case too). §4 ACCEPT (PENDING).
