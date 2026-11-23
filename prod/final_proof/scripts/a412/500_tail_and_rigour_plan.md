# 500 — the θ/t tail term, and the plan for a rigorous Y

## Tail term added to yest.py
At each Gauss radius, the strong residual r_ω is split by a 2-D FFT in (t, θ) (NTT = 64, NTH = 1024 points, alias-free for products up to |k| ≤ 20 and |m| ≤ 384). The modes go into two groups:
- **In band** (|k| ≤ K and |m| ≤ M_e, where M_e = M_in = 48 inside the zone r < r_d and M = 128 outside). These are covered by Galerkin orthogonality, so they get the (h/πp)² element weight, as before.
- **Out of band.** These are not orthogonal to gal's test space. For |m| > M_e the H²(φ) pairing gives the angular gain ‖φ_m‖ ≤ (r/m)²‖φ‖_{H²}. For |k| > K there is no gain; weight 1. This is not rigorous: the right weight on an exterior domain is Hardy-type, ~ r log r, but the k-tail is negligible anyway (below).

## Lz9 checkpoint (Z~12:48, |R| = 8.8e-5), r ∈ [8, 18]

| r | M_e | m-tail | k-tail |
|---|---|---|---|
| 10.1 – 11.9 | 48 | 0.7–1.9e-4 | ~1e-8 |
| 12.1 – 13.9 | 128 | ≤ 3e-9 | ≤ 4e-7 |

- **The tail is dominated by the zone cut**, |m| > 48 inside r < 12: 1.8e-4 on [8, 18]. That is about 10× the in-band element terms there, which are ≤ 1.4e-5.
- K = 10 harmonics is ample: the k-tail is 3e-7.
- So the zone edge has to move inward. The Z~8:48 solve is running; the band 5 < r < 8 must be checked after it.

## Plan for a rigorous Y (what the float estimator still lacks)
1. **ū must be one explicit function.** Base + gal + lift, where the lift is the *exact* Biot–Savart integral of liftbuild (ψ_L from the W vorticity), not either table interpolant (492). Every piece is then a finite sum of explicit functions (gal: per-element polynomials × Fourier; lift: Chebyshev-in-W-coordinates quadratures with an error bound; base: closed form). Rigorous cell enclosures of ū and its derivatives up to ψ'''' then follow from the orbit_sups machinery (465/485).
2. **Interior residual.** r_ω per element and Gauss radius, with interval arithmetic for the products. The L² norm comes from Gauss quadrature plus a derivative-bound remainder, the same way as cert_near's per-cell quadrature (487).
3. **Interpolation constant.** The in-band weight needs an explicit constant for a C²-conforming quasi-interpolant on [a, b] of degree p: ‖φ − Π_hφ‖_{L²} ≤ C₂(p)(h/2)²‖φ''‖. C₂(p) can be computed per p as the largest singular value of the 1-D projection-error operator, a small generalized eigenproblem, rigorously enclosed. The (h/πp)² used so far is the asymptotic L²-projection value.
4. **Out-of-band.** The angular tail as above, rigorous with the Hardy constant for m ≥ 1. For the time tail, use V's Hardy weight on the exterior domain; at 3e-7 it is irrelevant.
5. **The NK budget itself.** The 1e-4 target from 494 §3 uses rough guesses for ‖A‖ and Z₂. Once the certificate side has ‖A‖ in the same norm as Y, the target is fixed.

The rest of the certificate does not depend on the interior pieces being rigorous, so items 1–3 are standalone code work against a fixed float target.
