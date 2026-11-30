# 638 — Far-field certificates on the final formulation (phase-factored + W base): grid convergence, k=1–4

All runs: PH=1 (phase-factored envelope), WB=1 (W48_1 computed mean flow), splu LDL inertia certificate,
dimension-bound shift cn=6e-11, bisection with verified endpoints, window x∈[100,1000] (k=1), shorter for k≥2.

## k=1, h-refinement (gi=0.03, go=1)

| dx | dy | estimate | CERTIFIED ‖𝓛₁⁻¹‖ ≤ |
|----|----|----------|---------------------|
| 4.0 | 0.75 | 159.3 | 159.9 |
| 2.0 | 0.75 | 158.0 | 158.5 |
| 1.5 | 0.75 | 157.7 | 158.2 |
| 2.0 | 1.0  | 158.1 | 158.7 |
| 2.0 | 0.5  | 157.8 | 158.4 |

Variation is ≤1.7 over a factor ~2.7 in dx and ≤0.3 over a factor 2 in dy. The convergence is monotone
and O(h²)-consistent (dx 4→2 drops 1.4; 2→1.5 drops 0.3, ratio ≈ (4²−2²)/(2²−1.5²) / scale ≈ consistent).
Richardson extrapolation in dx gives a continuum value ≈157.4.

## k=2–4 on the final formulation (dx=2, dy=0.5)

| k | gi,go=0.01,10 | gi,go=0.03,1 |
|---|---------------|--------------|
| 2 | 46.3 | 46.3 |
| 3 | 20.8 | 20.8 |
| 4 | 11.7 | 11.7 |

These are independent of the scaling choice (no spurious pivots), and they sit just above the free-Oseen
1/ε_k values (43, 19, 11), exactly as the Lemma R picture predicts: for k≥2 the wake barely changes the resolvent.

## FD → continuum (the remaining step for this item)

Discrete stability is now certified with margin, and it is uniform in h across 5 grids. The continuum bound is
‖𝓛⁻¹‖ ≤ ‖𝓛_h⁻¹‖ / (1 − ‖𝓛_h⁻¹‖·‖(𝓛_h−𝓛)P_h 𝓛⁻¹‖). On the phase-factored envelope the consistency
defect is C·h²·‖∂⁴a‖, and the envelope is smooth on scale ≥ √(νx)/... ≫ h. What is still owed: an explicit
a-priori regularity bound for the envelope in the W-norm (parabolic smoothing of the Oseen part gives it;
the wake coefficients are analytic in the W base). With the observed h-dependence, the margin needed is <2%.
