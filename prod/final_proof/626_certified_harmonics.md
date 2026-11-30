# 626 — Certified far-wake resolvent bounds for k = 1–4 (discrete, floating-point-rigorous LDLᵀ inertia with a dimension-bound scaled-Rump shift)

## Method upgrade over 625
- **Shift.** c_n = 6e-11 ≥ (dim_real + 2)ε for every run (dim_real ≤ 3.9e5), so no factor column count is needed. This avoids extracting L and the memory blow-up that came with it.
- **Inertia bisection.** Bisect on s using the inertia count. The inverse-power estimate of σ_min (12 iterations) was too optimistic whenever singular values cluster: k=3 and k=4 showed 2 negative pivots, and k=1 on [100, 1000] showed 4, at s = 0.95·estimate. The certificate is the inertia, not the estimate.
- **Scaling.** Block operator in (ω, ψ) with g_i = 0.01, g_o = 10 (625).

| k | strip x | dx, dy | estimate ‖·⁻¹‖ | **certified ‖𝓛_k⁻¹‖_{W,L²} ≤** | free Oseen 1/ε_k |
|---|---|---|---|---|---|
| 1 | [100, 500] | 1, 0.5 | 122.6 | 129.1 | 170 |
| 1 | [100, 1000] | 1.5, 0.75 | 145.5 | **159.2** | 170 |
| 2 | [100, 600] | 1, 0.5 | 34.1 | 35.9 | 43 |
| 3 | [100, 400] | 1, 0.5 | 5.8 | 8.7 (×0.7 step; not bisected) | 19 |
| 4 | [100, 400] | 1, 0.5 | 4.3 | 6.4 (×0.7 step) | 11 |

Every certified wake value is **below** the free Oseen value at the same k: the wake is stabilizing beyond the band exit (623).

## In per-period units
k=1: 159/16.4 ≈ 9.7. The far field adds about 10 to b, consistent with 621/624. Overall b ≈ 15–20, where the budget closes with a 3–6× margin.

## Remaining for the continuum statement (unchanged from 625)
1. Interval assembly of B_w (or a relative-perturbation bound).
2. Discretization error, FD vs continuum.
3. Domain:
   - [1000, 2000] at coarse resolution;
   - beyond 2000 via the 622 tail;
   - the |y| ≤ 40 cut;
   - the sponge.
4. k ≥ 5: tail in k from Lemma R. ε_k grows like k², so ‖𝓛_k⁻¹‖ ≲ 1/ε_k ≤ 6.5 for k ≥ 5 even without the wake's help. Note that Lemma R bounds the free operator; the wake perturbation at k ≥ 5 is small, since ‖T‖ falls fast with k (624: 0.23 at k=2).
5. Coupling of the far field to the disc/strip block at x ≈ 100, which is the Schur interface.
