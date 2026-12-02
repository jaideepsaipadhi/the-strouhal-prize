# 711 — The mixed-norm certificate for q = ‖Ψⁿ(I−Π)‖ fails in the disc's wake: production ≫ admissible transport decay

farconst.py: base-flow quantities on r ≥ r₀ (orbit /tmp/R48M176, 16 phases, 256 angles, r up to 48):
| r₀ | min Ū_x | sup|∇Ω̄| | sup|Ω̄| | max U_r at r₀ |
|---|---|---|---|---|
| 3 | −0.118 | 1.17 | 0.90 | 0.80 |
| 5 | −0.056 | 0.69 | 0.69 | 0.95 |
| 8 | 0.107 | 0.59 | 0.55 | 1.00 |
| 12 | 0.315 | 0.43 | 0.43 | 1.03 |
| 20 | 0.560 | 0.23 | 0.31 | 1.05 |
(Ū_x < 0 inside r ≈ 6: the recirculation and near-wake shedding region. So "far" must start at r₀ ≳ 8.)

Weighted-enstrophy balance with w = e^{−αx}φ(r):
- transport decay rate ≈ α·min Ū_x − να²: 0.3α at r₀ = 12;
- production −∫wω u·∇Ω̄, with u the Biot–Savart velocity over the wake band (|y| ≲ 5): rate ≈ sup|∇Ω̄|·C_BS ≈ 0.43 × (2–5) ≈ 1–2;
- equivalence spread of the weight across the disc (x from −48 to 48): e^{96α}.
Balance needs α ≳ 3–7, i.e. a spread of e^{300+}. **No admissible weight.**
The vortex street keeps |∇Ω̄| ≈ 0.2–0.4 all the way to x = 48. Inside the disc the wake is not "far" in the transport-dominated sense
used by Lemma C at x ≥ 200 (where |∇Ω̄| is orders smaller and transit domination is ×1.19).

## Consequence
- The power-trick identity (710) is right, but q cannot be certified by an energy argument in the disc: the wake band
  x ∈ [0, 48], |y| ≲ 6 carries genuinely non-trivial perturbation dynamics (vortex street) that only the computation controls.
  Its dimension at resolution is comparable to R3's dense space (~1e4 nodes). **No large cut beyond R3 from this route.**
- The only domain-structural cut left would be **shrinking the disc** (R from 48 down to ~10–15, the near-body region) and
  moving x ≥ 15 into the strip/far-field machinery. That machinery is certified (660–664) but its wake constants were for
  x ≥ 100–200. Moving the interface into the strong wake is exactly what 691 found inconsistent (small-R cores do not carry the
  orbit's equations). That would need the orbit re-solved on the smaller disc with the strip attached at x = 15: a different
  discretization, not a cost trick.

## Where the cost stands
Rigorous route: dense on R3 space (~5.9e3) with Radau stepper, interface factorization, adjoint bootstrap ≈ 250–360 CPU-h.
The mathematical reductions available have now been used: R1 (no gain for Schur), R3, interface factorization, Weyl-Q
for the bootstrap. The remaining lever is hardware (~3 h on 128 cores), or the domain change above.
