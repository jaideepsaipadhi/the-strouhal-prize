# 470 — Crushing the multi-shoot cost: steep downstream weight plus a smaller near field (2·10⁴ → ~1.2·10³)

## 1. Mid field: the weighted Biot–Savart done properly, and the rate set by η

The comparison form now uses the conjugated variable q = ρw, with ρ = e^{−η(x−X0)}. The coupling becomes K_ρ q = ρ∇Ω·BS(ρ^{−1}q). Before, it was "unweighted approximation of the capped weight". The damping is ηU_x. (midharm.py, env ETA and WBS=1.)

- At η = 0.02 the properly weighted BS changes nothing: 16 → 16–17 modes at δ = 0.01.
- Steeper η moves the count explosion out to δ ≈ ηU_min.
- Too steep (η ≳ 0.3) and the downstream→upstream amplification e^{η(y−x)} of the weighted kernel takes over again.

Per-phase counts, X0 = 14:

| η \ δ_mid | 0.05 | 0.1 | 0.2 | 0.3 | 0.5 |
|---|---|---|---|---|---|
| 0.02 | 128 | — | 739 | 1138 | sat |
| 0.1 | 7–8 | 36 | 440 | 841 | sat |
| 0.15 | 4 | 9–10 | 244 | 650 | sat |
| 0.2 | 5–6 | 6 | 56 | 462 | 1252 |
| 0.3 | 26–30 | 28–31 | — | 100 | 885 |
| 0.6 | 244 | 246 | — | 257 | 278 |
| 1.0 | 728 | 728 | — | 728 | 728 |

(sat = saturates the ξ ≤ 3 basis.)

**So the mid-field energy rate is no longer capped at 0.02. It can be about 0.1–0.3 with tens of modes.**

## 2. Near field: the count slope is area/ν, so shrink b

Weyl gives N(δ) ≈ (1/4πν)∫(s+δ)_+ dA, so dN/dδ ≈ |D|/(4πν). Measured, this is 1218 per unit δ at b = 14. The constraint b ≥ 7 comes from the recirculation bubble (456 §6).

| δ | 0.05 | 0.1 | 0.2 | 0.3 | 0.5 | 0.8 |
|---|---|---|---|---|---|---|
| b = 14 | 92 | 145 | 258 | 372 | 586 | 859 |
| **b = 7** | **30** | **44** | **67** | **93** | **145** | **229** |

These are Galerkin counts; the rigorous route (464) costs about ×1.3.

Mid field starting at X0 = 7 (per phase):

| η \ δ | 0.05 | 0.1 | 0.2 | 0.3 |
|---|---|---|---|---|
| 0.15 | 6–7 | 13–14 | 264 | 704 |
| 0.2 | 6 | **9** | 63–64 | 499 |
| 0.3 | 36–37 | 36–37 | **41–42** | 114 |

## 3. Cost

Cost ≈ 2(n_near + n_mid,union)·K, where:
- K = 10/(0.8δ·T) periods;
- the factor 2 counts forward plus adjoint;
- the rate ≈ 0.8δ, as τ → 0 with Ritz-vector P (469);
- n_near is rigorous (×1.3) and n_mid,union is the phase union (×2.3).

| δ (b = 7) | n_near | n_mid (η) | K | period-integrations |
|---|---|---|---|---|
| 0.05 | 39 | 16 (0.15) | 15 | ≈ 1650 |
| **0.1** | **57** | **21 (0.2)** | **7.6** | **≈ 1200** |
| 0.2 | 87 | 95 (0.3) | 3.8 | ≈ 1400 |
| 0.3 | 121 | 262 (0.3) | 2.5 | ≈ 1900 |

The earlier estimate (469) was 2·10⁴. **The new optimum is ≈ 1.2·10³**, a 16× reduction. That is the same order as 456's original (unjustified) single-period count, but now with a correct structure.

## 4. What the steep weight costs elsewhere (conditions)

- **Multipole far→near (Lemma 3.1).** The remainder picks up a factor e^{η(X−X0)} = e^{18} at η = 0.2. It is paid for with n₀ → n₀ + 18/ln 2 ≈ n₀ + 26 extra multipoles, so the cost is only logarithmic.
- **Z3 → Z2 Biot–Savart back-coupling.** This is amplified by e^{η(X−x)}. It needs a finite-rank (hierarchical, low-rank) compression of the BS operator from the half-strip x > X onto x ≤ X − Δ. Those columns are solved as Z3 periodic slaves, with no monodromy. **[O]**
- **Glue (459) at b = 7.** The b/L trade-off has to be redone, because the glue term was about 0.15 per period at b = 14. It interacts with H4, which is still open.
- **Rigour.** All counts above are Galerkin numbers. The weighted mid form must go through the 467 programme (exact field values at Gauss nodes and analytic Biot–Savart). The steep weight makes the dynamic range e^{18}, so it needs care.
