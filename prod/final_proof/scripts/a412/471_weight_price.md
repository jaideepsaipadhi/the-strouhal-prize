# 471 — The price of the steep weight: η ≥ δ everywhere, low-rank far coupling, and the NK amplification cap

## 1. Damping is needed along the whole mid field (piecewise-η test)

Steep η only where ∇Ω is large, then shallow downstream. Counts are per phase, from X0 = 7:

| η profile | δ = 0.05 | δ = 0.1 | δ = 0.2 |
|---|---|---|---|
| 0.2 on x < 30, then 0.02 | 104 | 275 | 618 |
| 0.2 on x < 40, then 0.05 | 20 | 157 | 460 |
| 0.3 on x < 25, then 0.05 | 26 | 191 | 550 |
| 0.2 uniform (470) | 6 | 9 | 64 |

The downstream low modes have almost no dissipation (νξ_min² ≈ 2e-4), so they need ηU ≥ δ themselves.

**Consequence.** Certifying a rate δ over a mid field of length L at speed U ≈ 1 forces a weight ratio of e^{δL/U}. That is exactly the decay accumulated during transit. It is structural, not a choice.

## 2. Z3 → Z2 Biot–Savart back-coupling is low-rank (cheap)

Setup:
- sources: far wake x ∈ [97, 260], |y| ≤ 12;
- targets: Z2 cells, weighted e^{η(X−x)} sup_t|∇Ω|.

SVD of the discretised coupling:

| η | ‖T‖ | rank at abs tol 1e-2 | 1e-3 | 1e-4 | 1e-6 |
|---|---|---|---|---|---|
| 0.1 | 1.6e3 | 11 | 28 | 34 | 60 |
| 0.2 | 9.6e6 | 15 | 30 | 36 | 63 |

So the compression costs about 30–40 functionals. Each is a Z3 periodic-slave solve, with no monodromy. That part is fine.

## 3. The real price: the NK constants inherit the weight ratio

In the composite weighted norm, a unit weighted mass near x = X is actual vorticity e^{η(X−X0)}. Two things follow.

**The inverse bound.** The loop Z2 → Z3 → BS → Z2 has gain of order e^{η(X−X0)}. This is reflected in ‖F‖ ≈ ‖T‖ above. It is handled exactly by Woodbury, but the Woodbury inverse bound b then carries this factor.

**The nonlinearity.** In the weighted norm, ρ(v·∇v) with v = ρ^{-1}q gives L ∝ ρ^{-1} ≈ e^{η(X−X0)} downstream.

Newton–Kantorovich needs 2bLY < 1. With orbit residual Y ≈ 1e-4–1e-6, at least while the 1e-3 overlap gap is unresolved, the amplification has to stay ≲ 10–100. That means

**δ(X − X0) ≲ 3–4.5.**

## 4. Revised optimum (X0 = 7, X = 97)

| δ | e^{δ·90} | n_near (rig.) | n_mid (union) | K | period-integrations |
|---|---|---|---|---|---|
| 0.03 | 15 | ≈ 39 | ≈ 30 (η 0.05) | 25 | ≈ 3500 |
| **0.05** | **90** | **39** | **16 (η 0.15)** | **15** | **≈ 1650** |
| 0.1 | 8·10³ | 57 | 21 | 7.6 | ≈ 1200 — NK fails |

**Working point: δ = 0.05, about 1.7·10³ period-integrations, amplification ≈ 90.**

## 5. Levers left

- **Shorter mid field.** Starting Z3 at X ≈ 40 cuts the amplification to e^{δ·33}, which permits δ ≈ 0.1–0.13 and cost ≈ 1.2·10³. But group-A Theorem A was built at R0 = 200, so whether it applies at x ≈ 40 has to be checked. **[O]**
- **Better orbit residual Y.** This relaxes the cap logarithmically: every factor 10 in Y buys δ += 0.025. Resolving the 1e-3 overlap gap matters for the certificate too, not only for the orbit.
- **Keep the weight out of NK.** Run NK in the unweighted (algebraic group-A) norm and use the weight only inside the linear certificate. The norm-conversion factor is still e^{δL}, so this buys nothing unless the conversion is done on finite-rank pieces only. **[idea, unchecked]**
