# 901 — The infinite domain does not break the argument. The L² norm of 897 is wrong for the mean flow, and one change of norm fixes it; k ≥ 1 is handled by a short energy lemma. A computed wake out to a few thousand radii is still needed.

Constants marked (float) are floating-point evaluations of explicit formulas. Lemmas E and S0 are proved here and need an independent reading.

## 1. The problem
Behind the body the mean velocity deficit decays like x^{−1/2} over a width x^{1/2}, so ∫|v|² diverges. A correction that changes the drag has such a tail. On the unbounded plane the mean part (k = 0) of a correction is therefore **not in L²**, and ‖𝒜‖ measured in L² (894–900) is infinite there. It was finite only because of the cut at r = 48. The k ≥ 1 parts do not have this problem.

## 2. Mean flow: the norm that works
Use, for k = 0 only,

  ‖v‖₀ = max( ‖v₂‖₃, ‖v‖₆, ‖∇v‖₂, ‖∂₁v‖_{6/5}, ‖Δv‖₂ ),  forces in L^{6/5} ∩ L².

This is the standard Oseen space X^{2,q} at q = 6/5. Galdi (arXiv:1506.02945) uses exactly this splitting for the time-periodic cylinder problem: X^{2,q} for the mean, L² for the oscillating part. There the linearised steady operator is Fredholm of index 0 for q ∈ (1, 6/5]. That paper is a conditional bifurcation theorem; it does not give existence at a chosen Re.

**The nonlinearity closes at q = 6/5:**
- mean × mean: ‖v·∇v‖_{6/5} ≤ ‖v₁‖_∞‖∂₁v‖_{6/5} + ‖v₂‖₃‖∇v‖₂;
- wave × wave: v_k·∇v_{−k} ∈ L¹ ∩ L² ⊂ L^{6/5};
- mean × wave stays in L²: ‖v₀·∇v_k‖₂ ≤ ‖v₀‖_∞‖∇v_k‖₂ and ‖v_k·∇v₀‖₂ ≤ ‖v_k‖_∞‖∇v₀‖₂.

**Lemma S0 (sup bound without L²).** If v = 0 on the boundary, v ∈ L⁶, Δv ∈ L², then ‖v‖_∞ ≤ 0.867 ‖v‖₆^{3/4}‖Δv‖₂^{1/4} (float).
*Proof.* v = G_s(s²v − Δv), with G_s the Dirichlet Green function of s² − Δ, and 0 ≤ G_s ≤ K₀(s|x−y|)/2π. Hölder gives ‖v‖_∞ ≤ 0.595 s^{1/3}‖v‖₆ + ‖Δv‖₂/(2√π s); optimise s. ∎

**Kernels (float, `oseen_weak.py`).** Weak norms of the Oseen tensor at ν = 0.04: E₁₁ in L^{3,∞} (0.92), E₁₂ and E₂₂ in L^{2,∞} (0.20 each), ∂₂E₁₁ in L^{3/2,∞} (1.95). They are flat over five decades of level, so these are the exact critical exponents. The drop in the E₁₁ row at the lowest levels is the end of the test grid (r = 10⁷).

## 3. Mean flow: the far tail is a contraction
With weak Young (Riesz rearrangement plus the Lieb–Loss constant) every output norm is at most c·‖f‖_{6/5}: c = 0.95 (v₂), 13.8 (∇v), 2.5 (v). The multiplier constant c₁ for ∂₁v is not computed; 1, 4 and 10 are tried. Coupling to the wake beyond R₁, for a Gaussian-wake model with drag 1.4 (`tail0.py`):

| R₁ | 48 | 200 | 800 | 2000 | 5000 | 10⁴ | 10⁵ |
|---|---|---|---|---|---|---|---|
| θ, c₁ = 4 | 4.05 | 2.63 | 1.68 | 1.26 | **0.95** | **0.77** | 0.39 |
| θ, c₁ = 10 | 5.5 | 3.4 | 2.1 | 1.5 | 1.11 | **0.88** | 0.42 |

θ → 0 like R₁^{−1/4}. So **the k = 0 far wake is a small perturbation of Oseen in this norm.**

This corrects the reading of 603 ("not a small perturbation at any R") and removes the logarithmic growth in window length found in 124. Both are true of the isotropic or L² norms used there. The gain comes from treating v₂ and ∂₁v separately.

## 4. Waves (k ≥ 1): Lemma E
Let div u = 0, M = sup|u|, v ∈ H¹₀ of any open set, div v = 0, and ikΩv + u·∇v − νΔv + ∇p = f. Then

  ‖v‖₂ ≤ s²‖f‖₂,  ‖∇v‖₂ ≤ (s/√ν)‖f‖₂,  s = [M/√ν + √(M²/ν + 4kΩ)]/(2kΩ).

*Proof.* ⟨u·∇v, v⟩ is imaginary and ⟨∇p, v⟩ = 0. Real part: ν‖∇v‖² ≤ ‖f‖‖v‖. Imaginary part: kΩ‖v‖² ≤ M‖∇v‖‖v‖ + ‖f‖‖v‖. Insert the first in the second: kΩs² ≤ (M/√ν)s + 1 with s² = ‖v‖/‖f‖. ∎

| k | 1 | 2 | 3 | 4 | 8 |
|---|---|---|---|---|---|
| bound, M = 1 | 175.5 | 45.1 | 20.6 | 11.9 | 3.3 |
| exact, uniform flow | 170.4 | 42.7 | 19.0 | 10.7 | 2.7 |

The bound is within 3 % of the exact value at k = 1. The full wake transport is included, so no smallness is needed for it. (A one-parameter shear test gives 149 and 146 at x = 100 and 1000, below the bound.)

Only the production term v·∇ū is left. With M = 1.05, s²·sup|∇ū| is 1.08 at x = 735, 0.80 at 1000, **0.54 at 1500**, 0.40 at 2000. So the k ≥ 1 tail closes from x ≈ 1000–1500 with no computation. This replaces the R-bound and weighted-norm programme of 555 and 620 for the far tail. Outside the wake |∇ū| ~ 0.2/r², so there it is small already at r = 48.

## 5. Cost on the slow modes: none
The slow modes on r < 48, mean part (`meanmode.py`, grid g1):

| | total X norm | ‖v‖₂ | ‖v‖₆ | ‖v₂‖₃ | ‖∇v‖₂ | ‖∂₁v‖_{6/5} | ‖Δv‖₂ |
|---|---|---|---|---|---|---|---|
| U | 5168 | 2080 | 481 | 144 | 1470 | 1500 | 1830 |
| V | 971 | 824 | 54 | 64 | 146 | 414 | 477 |

- The new norms are not larger than the old ones.
- The left mode w pairs with a force in L^{6/5} through ‖w₀‖₆ = 0.029 on r < 40, against 0.067 in L².
- For U₀·∇U₀ the L^{6/5} bound is 7.1e5, against 4.9e5 in L². The product of size and pairing drops.
- In 40 < r < 48 w₀ jumps (‖w₀‖₆ to 0.118). I read this as an effect of the cut's closure rows; not checked.

The budget of 897/900 has not been recomputed in the new norm.

## 6. What the infinite domain now requires
1. **A computed approximate inverse on the wake strip**, 48 < x ≲ 1500 for k ≥ 1 and 48 < x ≲ 5000–10⁴ for k = 0. The exterior solver W reaches x = 2000 and then maps to infinity. The strip is long but smooth.
2. **Gluing**: inner disc, strip and proven tail in one approximate inverse, with cut-off commutators bounded.
3. **A residual in L^{6/5}** over the long wake for k = 0, which is stricter than L² on a large area.
4. c₁, and interval versions of the constants above. The tail numbers use a wake model, not the computed wake.

None of these looks like a missing idea. Item 2 is where a surprise is most likely.

## 7. The outer solver's own error: a real defect, found and fixed
Changing the number of wave harmonics in W from 6 to 4 moved the orbit by 1.1e-3. The vorticity in W had barely changed (4e-7). The cause was in `couple.py`, in the integral that turns W's vorticity into boundary data:
1. **Midpoint rule with a cell size that jumps between W's domains.** The cell count was tied to the number of harmonics, so changing harmonics changed the quadrature error.
2. **A sharp cut** at x = 36 between inner and outer vorticity.
3. **The ψ blend started at η = 4.5**, where the logarithmic kernel is evaluated on top of vorticity that is still about 1e-2.

Fix: Gauss panels, a smooth partition of unity on 36 < x < 45, a closed-form phase, and the ψ blend moved to η = 7–7.95.

| 6 → 8 harmonics | g_A change (weighted by 1/|m|) | g_B |
|---|---|---|
| old quadrature | 4.1e-5 | 2.3e-8 |
| new quadrature | **6.0e-8** | 3.9e-9 |

As a flow change, 6 → 8 harmonics now costs **3.5e-6** (ℓ¹). The harmonic cut in W is no longer an issue.

**Correction to 898–900.** The old orbit was coupled to the wrong boundary data. Applying the fix moves it by **1.6e-3** (ℓ¹; the prediction from the 2-mode model), and Ω from 0.3831587 to 0.3831621 (0.3831607 after the later round). The allowed Y is 2.9e-4. So "Y_join ≈ 4e-6" and "margin 2.8" in 900 described convergence to a wrong target, and are withdrawn.

## 8. Re-coupling with the fixed quadrature
| round | mismatch g_A (weighted) | as an orbit change (ℓ¹) |
|---|---|---|
| old orbit | 9.7e-5 | 1.6e-3 |
| after the first jump | 3.1e-5 | 5.7e-4, U-part of opposite sign (overshoot 37 %) |
| after a secant step (scaled by 1/1.37) | 1.9e-5 | **8.0e-5** |

The last mismatch has almost no part along the slow mode U. Ω = 0.383160681. New orbit: data/session_894/orbit_g5_K16.npz (the old one is in git history).

**Budget now** (ℓ¹, L²-based norm of 897, allowed Y = 2.9e-4 conservative): Y_grid ≈ 1.0e-4 (estimate, 899) + Y_join 0.8e-4 ≈ **1.8e-4, margin about 1.6**, before W's own grid error (§9). One more round should cut Y_join further.

## 9. W's grid error: only a rough size
- 16/32 against 20/40 at 6 harmonics, both with the old quadrature: 1.2e-4 (ℓ¹) with Γ.
- 16/32 with 6 harmonics against 20/40 with 4, new quadrature: 3.0e-4, mostly in k = 3. This mixes grid and harmonic cut.
- 22/44 and 24/48 ran out of memory. So the error of the production grid 20/40 is **not measured**. If W converges spectrally it is well below 1.2e-4.

## 10. Status of step 1
Open: W's grid error at 20/40; Z₀ on g5 with Γ; Γ re-measured with the fixed quadrature; Γ on untested directions; the budget in the new k = 0 norm.
