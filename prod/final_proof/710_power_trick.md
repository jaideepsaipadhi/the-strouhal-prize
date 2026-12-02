# 710 — The larger cut: power trick + finite-rank Woodbury. Needs k·n ≈ 300 periods instead of ~6e3 columns, if one certificate holds

## Why one period cannot be certified
Far-field perturbations are transported, not dissipated: disc diameter 96 at U ≈ 1 means a residence of ~6 periods. Many Floquet
multipliers sit at |μ| ~ 0.6–0.9, and no single-period contraction exists on most of the space. (Weyl, 709: strict dissipation would need
~2e3 directions.)
Velocity-energy weights cannot capture transport. In a uniform stream with w = e^{−αx}, transport gives −½αU∫w|u|², and the
pressure commutator gives +αU∫w u_x² (p ≈ −U u_x). The net is **½αU∫w(u_x² − u_y²): indefinite.** Irrotational parts do not advect,
so any outflow certificate must be **vorticity-based in the far field** (weighted enstrophy, no pressure), with energy only near the body.

## Identity
(I − Ψ)⁻¹ = (I − Ψⁿ)⁻¹(I + Ψ + … + Ψⁿ⁻¹).
With V = span of k vectors (Schur/Arnoldi vectors), Π its projector, A = Ψⁿ:
- (I − AΠ)⁻¹ = I + AΠ(I_k − ΠAΠ)⁻¹Π: **exact from the k columns AV** (k·n periods);
- ‖(I − A)⁻¹‖ ≤ c/(1 − c·q), with c = ‖(I − AΠ)⁻¹‖ and **q = ‖Ψⁿ(I − Π)‖** (the certificate);
- ‖Σ_{j<n}Ψʲ‖ ≤ Σ_j M_{jT} (bootstrap of 704/706 over windows jT).
The bordered (phase) version is the same with the border carried along.

## Spectrum of Ψ₀ (disc-only, zero tables; Arnoldi, 60 steps, arn0.py)
|μ| top: 1.005, 0.930, 0.902, 0.830, 0.808, 0.789, 0.774, 0.738, 0.738, 0.725, 0.724, 0.674, …
#{|μ| > 0.5} = 5, 14, 18, 21, 24, 25 at k = 10 … 60 (saturating ~25–30); #{|μ| > 0.3} ≈ 50.
With n = 8: 0.5⁸ = 4e-3 and 0.7⁸ = 0.06. **Spectrally, k ≈ 30–50 makes Ψ⁸ ≈ rank k + 0.06.**
Cost: k·n ≈ 40·8 = 320 periods, against ~6e3 columns (R3) or ~2.2e4: **×20 (×70 vs full).**
For the full coupled Ψ (exterior attached) the same is expected; it remains to measure.

## The one open certificate: q = ‖Ψⁿ(I − Π)‖ ≤ ~0.1, deterministically
Spectral smallness is not enough (non-normal transient growth). Plan for an energy-type certificate in a **mixed norm**:
- near body (r ≲ r₀): energy, with growth confined to ≤ 60 directions at rate > 0.05 (709), and those directions taken into V;
- far field: weighted enstrophy ∫w(x)ω², with w decreasing downstream. There is no pressure; transport gives decay at rate α·U.
  The production u·∇Ω̄ is nonzero only in the wake strip, and the Biot–Savart velocity is bounded by vorticity (weighted).
- the interface between the two (r ≈ r₀) is the coupling term; this is where Lemmas C/G (674, weighted transport coercivity and
  one-way gluing) already did the analogous job for the strip.
Over n periods: the far field flushes (n·T ≳ residence time) and the near-body complement decays except through the
k captured directions. The leakage into those directions is now finite-dimensional, k observables, so it can be computed:
k adjoint runs, or k forward columns plus duality.
**Next:** write the mixed-norm estimate for one period with explicit constants. Lemma C's weight function and the 709 eigenvectors are
the inputs.
