# 861 — Spectrum of P·J₀ at k = 5 with the reduced exact-mean PC: away from 0, but not near 1, so the PC is not contracting on its own

Arnoldi, 40 steps, on P·J₀ restricted to harmonic 5 (reduced basis, loaded all-k PC; defl.py). Ritz values λ of PJ:
- min |λ| = **0.33** (bounded away from 0, unlike 849's cloud around the origin with bm=1);
- max |1 − λ| = **2.0**;
- 36 of 40 Ritz values have |1 − λ| > 0.5.

So the per-k PC turns PJ into an operator whose spectrum sits in a bounded region excluding 0. That is why GMRES converges (1e-6 in 100 its, 859). But I − PJ is **not** contractive (spectral radius about 2), and the out-of-disc part is not a small set: it grows with the Krylov dimension, as in 849. **Woodbury deflation at small rank is not available.**

## Consequence for 𝒜
The natural contracting 𝒜 is now a **fixed polynomial in the PC**: 𝒜 = q(PJ)·P with fixed q of degree d, for example the GMRES or Chebyshev polynomial fitted to a spectral enclosure of PJ. Then
  Z₁ = ‖I − 𝒜J‖ = ‖p(PJ)‖,  p(z) = 1 − z q(z),  p(0) = 1.
This is a bona fide linear 𝒜, so NK applies. Its size is set by max_spec |p| times the non-normality of PJ.
- Per k, GMRES gives about 1e-2 at d = 30 and about 1e-6 at d = 100 (859/860).
- All k together, the union of the per-k enclosures has to be covered. GMRES on all-k J₀ was at 0.14 for d = 80 (860).

The cost of one 𝒜 application is d × (PC + J) ≈ d × 4–14 s, with the PC factors streamed from disk. So d ≈ 150 is 10–35 min per 𝒜. A 10–20-step GKL estimate of Z₁ is then many hours on this box. That's feasible but slow, and still to be done with the k-coupled J and Γ.

Next steps, in order:
1. **Speed.** About 14.5 s per PJ step even with one harmonic active (skipping the absent k in pc_apply, now in galred). Profile it: the Jv in the reduced space does full↔reduced maps on 574k vectors.
2. Get the spectral enclosure of PJ over all k, by restricted Arnoldi per k as here. Then design q, Chebyshev on an ellipse, to cover the union.
3. Z₁ by random-start GKL on p(PJ) with the k-coupled J, then add Γ.
