# 196 — H4′: the weighted row in the k ≠ 0 norm (finishes the decay item) and its price

## 1. What the k = 0 data need from the k ≠ 0 fields
k = 0 data G = Σ_j v_j⊗v_{−j} (+ ū⊗v + v⊗ū). Needed (188-H4, 195-I): (a) ‖r^{1/2}G‖_{L²} (weighted-Riesz input, and 195-I);
(b) ‖r∇G‖_{L²} (195-I second boundary term). Ladyzhenskaya (‖f‖₄² ≤ 2^{-1/2}‖f‖‖∇f‖ on R², extension across the wall by 0):
- (a) ‖r^{1/2}v⊗w‖ ≤ ‖r^{1/4}v‖₄‖r^{1/4}w‖₄, and ‖r^{1/4}v‖₄² ≤ 2^{-1/2}‖r^{1/4}v‖(‖r^{1/4}∇v‖ + ¼‖v‖) (∇r^{1/4} = ¼r^{-3/4}e_r, r ≥ 1).
- (b) ‖r∇(v⊗w)‖ ≤ ‖r^{1/2}∇v‖₄‖r^{1/2}w‖₄ + ‖r^{1/2}v‖₄‖r^{1/2}∇w‖₄, with ‖r^{1/2}g‖₄² ≤ 2^{-1/2}‖r^{1/2}g‖(‖r^{1/2}∇g‖ + ½‖g‖).
**H4′ row (definition):** on each k ≠ 0 harmonic, ‖v‖_{H4′} := ‖r^{1/2}v‖ + ‖r^{1/2}∇v‖ + ‖r^{1/2}∇²v‖ (weighted H², weight r^{1/2}).
Then ‖r^{1/2}G‖ + ‖r∇G‖ ≤ C_L Σ_j ‖v_j‖_{H4′}‖v_{−j}‖_{H4′} with C_L = 2^{-1/2}·(3/2)·(1 + 2) ≤ 3.19 (crude; per pair), so 195-I holds
and the decay item is **finished at the level of norms**: G's boundary terms vanish for every x in the NK ball.

## 2. The price: the k ≠ 0 inverse must be bounded into the weighted space
For |k| ≥ 1 the Oseen-type resolvent kernel decays exponentially off the wake and like e^{−κ_k x} along it (κ_k ≈ k²Ω²ν for small kΩ;
κ₁ ≈ 0.0059, κ₂ ≈ 0.0235 at Re = 65 — 133 row 8). A commutator estimate ‖r^{1/2}K u‖ ≤ ‖K‖‖r^{1/2}u‖ + ‖|x−y|^{1/2}K‖_{op}‖u‖ gives an
extra factor of order ∫ x^{1/2}e^{−κ_k x}(…)dx ~ Γ(3/2)κ_k^{−1/2}·(kernel scale): **≈ 12 at k = 1, ≈ 6 at k = 2, → O(1) for large k**
(IND order-of-magnitude; the wake-window length 1/κ₁ ≈ 170 exceeds the R_D = 100 box, so it cannot be measured on the current FD grids —
it can on the R = 200 orbit, which covers 1.2 decay lengths at k = 1 and 4.7 at k = 2).
So H4′ is a **design cost concentrated at k = 1, 2** (×≈6–12 on the k≠0→k=0 coupling rows), not a structural obstruction.
**Status: H4′ DEFINED and the product/decay estimates PROVED (constants explicit); the weighted k ≠ 0 inverse bound (the price) is
OPEN — measure on the R = 200 orbit (k = 1, 2), prove via the commutator estimate.**

## 3. What cannot close this run (honest)
| item | blocker | what is ready |
|---|---|---|
| H1/H3 (inner k=0 inverse on [1,200], transmission to group A) | the R = 200 orbit (DNS stage S0 at t≈1230/4000, then Newton S1, S2) | GAL_R code path + tested pipeline; group-A interface list (A-iii) |
| certified border solve X̂₀f_b | = one application of H1/H3's inverse | f_b definition (190) |
| Theorem-A conditions | (A-iii), (A-vi) need the orbit; (A-i) Γ₁ localisation, (A-ii) Z2_par, (A-iv) ε_ell, (A-v) exact-Oseen constants are each multi-round analysis items (the A-rounds took 16 referee rounds to reach the current state) | Theorem A consolidated (195) |
| H11 certificates | certify the above once they exist | arb pipeline (defect_dd, agrp_* scripts) |

## Referee 196
- §1 AMEND: gradients and product rule ACCEPT; recomputed per-pair constant ≈ 3.005 (0.884 + 2.121) ≤ 3.19. **Gap 1:** zero extension across
  r = 1 is valid for r^{β}v (no-slip) but NOT for ∇v (nonzero at the wall) — the ∇v terms in (b) need an exterior extension (e.g. inversion
  reflection across r = 1), which changes C_L. **Gap 2:** the ū⊗v + v⊗ū terms are not estimated (ū → e₁ ≠ 0 at ∞): need
  ‖r^{1/2}ūv‖ ≤ ‖ū‖∞‖r^{1/2}v‖ plus the gradient term. "Finished at the level of norms" withdrawn → **REDUCED**.
  Weighted H² is the sensible row.
- §2 AMEND: commutator bound valid (√r(x) ≤ √r(y) + |x−y|^{1/2}); factors are order-of-magnitude with a ×2 uncertainty:
  Γ(α+3/2)/Γ(α+1)·κ^{-1/2} = 11.5 (k=1, α=0), 5.8 (k=2), 7.3 (α=−½); the same bound is needed for r^{1/2}∇K, r^{1/2}∇²K. The R = 200
  orbit pins k = 2 but NOT k = 1 (≈half the x^{1/2}e^{−κ₁x} mass lies beyond x = 200).
- §3 ACCEPT (+ Gaps 1–2 added).
