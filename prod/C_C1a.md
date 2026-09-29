# C_C1a — spec_residual.py: exact continuum residual and a rigorous weighted sup bound (Sept 25)

Files: `spec_residual.py` (library + CLI), `spec_residual_test.py` (tiny tests, 33 s CPU), `spec_residual_time.py` (timing, 4 s).

## What it does
1. **Exact residual (no rounding, no aliasing, no truncation).** x̄ is given as coefficients C[k,j,m] (Fourier τ × Chebyshev s = 2ξ/L−1 × Fourier φ). Floats are dyadic, so x̄, Re, Om and L := fl(ln Rn) are exact rationals. δ(s) is **defined** as a dyadic degree-10 Chebyshev polynomial. It matches 0.25e^{−ξ/2} to 1e-11; a(−1) = 0.75 and a(1) = 0.975. The code computes
   HF = Re·L²·Θ³e^{2ξ}F_ω = 8P2ω + 2L²P0ω − 2ReL·Θ²J_s − ReL²·Om·E·Θ³ω_τ and
   HG = L²Θ³G = 4P2ψ + L²P0ψ + L²EΘ³ω
   in exact integer arithmetic: python-flint fmpz_poly with Kronecker substitution, and Chebyshev products done in Laurent form.
   E is the dyadic Chebyshev series of e^{2ξ}. Its Wiener remainder is bounded by rE ≤ 9.3e-29 (Bessel-I bound). That is the only non-exact item.
   Θ³ is used for evaluation only. The bounded quantities are the unscaled F_ω = e^{−2ξ}Θ^{−3}HF/(ReL²) and Δψ+ω.
2. **Rigorous bound** of sup_{s,φ} W^p|F_k| for each harmonic k. W² = (1+r)(1+r−r cos θ), and `cap=h` gives the ASM_YNORM Ŵ. p is a parameter; ASM_THEOREM §8.4 moved from W⁴ to W³.
   Method: a fixed cell grid in (ϑ = arccos s, φ), clustered at the wake. Per cell, |Q| ≤ |Q(c)| + |∇Q(c)|·h + ½(second-derivative bounds). Those bounds are rigorous Wiener sums Σj²|c|, Σj|m||c|, Σm²|c|. Float-evaluation radii are explicit.
   The weight e^{−2ξ}W^pΘ^{−3} is bounded on each cell by monotonicity in (a, φ, r), with cells aligned to 0 and π. Then branch-and-bound bisection runs on cells above 0.5·max. The maximum over all live cells is returned, together with a sampled lower bound.
3. **Wall rows ψ(−1) and ψ_ξ(−1):** exact, with the sup over φ taken as a Wiener sum.
4. **Outer DtN rows, drag row and amplitude/phase row:** computed in **floats only**, through spec_core.Spec.resid with this δ polynomial monkey-patched in. **Not rigorous.**
5. Also provided: `from_spec_grid` (Spec grid vector → coefficients, round-trip error 4e-15), `fixS_defect`, and a CLI.

## Tests (all tiny, total 33 s CPU)
- **T1**, against the independent evaluator spec2_residual.evaluate with the same a(ξ), on a random real Fix(S) field (K=1, J=7, M=4):
  - ω-equation: difference 3.4e-11 against |F| ≤ 4.6.
  - ψ-equation: difference 8e-7 against |G| ≤ 3.2e4, i.e. relative 2.5e-11. That is float error in spec2.
- **T2**, manufactured fields with known exact F. With H = Θ³g exactly, F = e^{−2ξ}g.
  - g = 1: bound 4.12229e4 against true sup 4.12131e4 (ratio 1.0002).
  - g = 1e-3·T₃(s)cos5φ: ratio 1.0001.
  - Both bounds lie above the true value.
- **T3**, random field: the rigorous bound is at least the dense-sample sup for every k. The ratio of bound to sampled sup is 1.000–1.005 for both equations.
- **T4:** for an S-invariant x̄ (ψ, ω pseudoscalar: C[k,j,−m](−1)^k = −C[k,j,m]), the residual is S-invariant with defect 0 (exact).
- **T5**, capped Ŵ³ weight: the upper/lower ratio is 1.006–1.96 at the tiny test grid. It shrinks as more branch-and-bound levels are added (checked: 92 → 8.3 → 2.9 with levels 0/6/10).
- **Timing:** the exact stage takes 1.0 s at 5×16×25 and 2.7 s at 7×24×33 per field, roughly linear. Estimate for the production size (17×64×97): exact stage about 1–3 min, bound about 1–5 min.

## Findings and open issues
1. **The Wiener-in-φ bound as planned in round 5 is unusable.** It uses the geometric series for Θ^{−1}, W⁴ by Jacobi–Anger, and disc convolution, and it is implemented as `weighted_sup_bound` and kept. It overestimates by **4×10⁵** on T2 (1.66e10 against 4.12e4). The reason: Θ^{−3} (6.4e4, peaked at the wake φ=0) and W⁴ (peaked upstream) are large at different φ, and a coefficient sum cannot see that. Round 5's estimate of a "factor 2–3 loss" is wrong. The cell method replaces it and uses Wiener sums only for derivative constants. It is tight to ≤ 0.5% on smooth fields.
2. **The outer DtN, drag and phase rows are not rigorous.** Λ (omann matrix), the Oseen symbol, and s_src need interval Bessel and Λ enclosures. This is the next item.
3. **Row norms are not final.** Y3 (ψ rows in the elliptic/graph norm) and Y2 (k=0 as flux ∇·G + mass) are not implemented. Returned: the weighted sup per k, plus the Y4/Y5 weights via p and cap. ρ^{|k|} is to be combined by the caller.
4. **Consistency of δ.** The spectral orbit, and the NK map, must use this exact δ polynomial (`Metric.dcoef`), not 0.25e^{−ξ/2}. The difference is 1e-11. Otherwise the certified F is for a slightly different map.
5. **Rigour assumptions.** IEEE round-to-nearest. np.cos, np.exp and np.sin are accurate to a few ulp, covered by 1e-14..1e-15 inflation. mpmath Bessel-I at 200 bits.
6. **No bound on the real orbit.** The spectral orbit does not exist yet: spec_orbit was REJECTED in MORNING_RUNS. So C3's marginal 6e-6 cannot be checked. See the conditional MORNING_RUNS entry.

## Referee (C1a)
Verdict: CERTIFIED_WITH_PATCHES (interior residual bound only; outer, drag and phase rows are NOT certified).
- Reran spec_residual_test.py: all tests OK, 31 s user CPU (54 s wall). T1 psi-eq abs diff 8.1e-7 on |G|=3.2e4 (rel 2.5e-11), T2 ratios 1.0002/1.0001, T3/T5 OK.
- Audited _cells_bound: 2nd-order Taylor in (v,phi) with Wiener 2nd-derivative constants is valid. Weight enclosure is valid: Theta=1-a cos phi and theta=phi-a sin phi are linear in a and monotone in phi on each half-circle cell, so the corners give extremes; theta maps [0,pi] to [0,pi]; W^2=(1+r)(1+r(1-cos theta)) is monotone in r. Branch-and-bound keeps every live cell, so the returned max is rigorous. The float-evaluation radii are crude but conservative.
- Patch (doc): the test log gives max|delta_poly-0.25e^{-xi/2}| = 9.8e-12, not 9.8e-12.
- Flag: MORNING_RUNS "C3 addendum" uses delta=0.25exp(-0.3 xi) (deg 4) and a "C1a Wiener sum" criterion. That conflicts with C1a (delta=0.25e^{-xi/2} deg 10; the Wiener-in-phi bound overestimates by about 4e5). One delta must be fixed for C2, C1a and C3 together, and the C3 criterion must use cell_sup_bound.
- The spec_residual morning entry stays CONDITIONAL and is NOT APPROVED: its input orbit does not exist.
