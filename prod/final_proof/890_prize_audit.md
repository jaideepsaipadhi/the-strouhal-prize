# 890 — Audit: every term of the NK inequality, with its status (2026-12-19)

> **CORRECTION (891):** Z0-a is invalid (measured at Re 65). Z0-d is negative at K = 10 (446, 530, 684). Z0-b's "probably good enough" is withdrawn. Z2-a must use the H²/L² pair. Read 891 before using the ranking or the order below.

The route is the 840 one: Re = 50, space-time Newton–Kantorovich, gal near field at R = 48, with Option-E exterior coupling.

Status labels:
- **R**: rigorous.
- **E**: floating-point estimate.
- **M**: missing.
- **C**: conflicting across eras.

The Re = 65 / R₀ = 300 ledger (02) is a different setup. Its constants are carried only where 400 §2 says they are conservative for Re 50.

## The inequality
From N0 (01) and the 364 sharpening, a unique zero exists in B(x̄, r) if

  (1 − Z₀)² > 2 Z₂ Y₀,

where:
- Y₀ = ‖𝒜F(x̄)‖_X;
- Z₀ = ‖I − 𝒜 DF(x̄)‖_X;
- Z₂ = Lip(𝒜 DF) ≤ ‖𝒜‖_{Y→X} · Lip(DF), with Lip(DF) ≤ 1 in the adopted X/Y (01).

Rough consequence:
- Y₀ ≤ ‖𝒜‖ ‖F‖_Y and Z₂ ≈ ‖𝒜‖, so we need ‖F(x̄)‖_Y ≲ (1 − Z₀)² / (2‖𝒜‖²).
- 871/874 measured ‖J⁻¹‖-type gains of order 10²–10³ (the Oseen transient).
- That gives a residual target of **5e-5 down to 5e-7**, depending on ‖𝒜‖.
- **‖𝒜‖ for the present 𝒜 has not been measured** (item Z2-a). It sets the Y target, so it is the next cheap number to get.

## Term by term

| # | item | status | where | comment |
|---|---|---|---|---|
| F1 | F is exactly quadratic; Lip(DF) ≤ 1 in X/Y | R (01, ASM §8, §10.3) | 01 | ASM §12's j=0, k=0 monomial was flagged BLOCKING; resolved by LIP/06/07 in the Re 65 ledger. **Re-check for the Re 50 / R = 48 norm actually used in 871 (h1gram H¹), which is not ASM's X.** |
| F2 | DF used in Z₀ is the true DF | **M** | 840, 841, 846 | 885–889 measure Z₀ for J_gal with **DtN rows**. 840 says that is not DF_true. DF_true = J_gal − E_rows·Γ. Γ and Γᵀ are built (846, dot test 2e-5; Ω column 847) but cost 18–25 min per application, and **no Z₀ has ever been measured with Γ included**. |
| Z0-a | Z₀ on harmonics k ≤ 4, bordered, H¹ | E: 3.4e-3 (889) | 889 | ω = 0.73 damped Neumann, d = 16. Float power iteration, so a lower bound on the norm. |
| Z0-b | Z₀ with k = 5…10 | M | 885 | Parity-extrapolated blocks are 1e-2 per k. Coupled measurement not run (disk/RAM). |
| Z0-c | Z₀ including Γ (F2) | M | — | Γ is a rank-limited trace coupling (rows at r = R only). Effect on Z₀ unknown. |
| Z0-d | Galerkin tail Z₀ (k > 10, out-of-band m, radial) | partly R | 04, 78, 101 | Lemma T is PROVED in L² (04). Its constants (β > 0 needs k₀Ω > G + C_U√(s/ν)) are INDICATIVE, with k₀ ≈ 25–30 at Re 65. The orbit has K = 10, so the tail starts at 11: **check β at k₀ = 11, Re 50**. If β ≤ 0, the core must grow to K ≈ 25. v99 says the harmonic decay of 0.43/k already forces K ≈ 20–22 for Y (see Y-c). |
| Z0-e | rigorous upper bound on ‖I − 𝒜J‖ for the finite core | M | 840 §5 | Power iteration only gives lower bounds. Needs an interval-arithmetic enclosure of the 2e5-dimensional operator. One option is to bound ‖E^d‖ through a computed basis plus residual; the 827 random-start KW bound is probabilistic only. This is a major build. |
| Y-a | ‖F(x̄)‖ of the gal discretisation | E: 1.89e-6 (830, coefficient norm) | 830 | Not in the Y = ℓ^∞_k(H⁻¹) norm. Target 5e-7 to 5e-5. |
| Y-b | coupling / closure residual (gal ↔ exterior W) | E: 1.5e-5 disc + 2.6e-5 gluing ≈ 4.1e-5 (718–724) | 714–724 | Measured on the Floquet route's budget (6.6e-5). **Above the space-time target** unless ‖𝒜‖ ≲ 1e2. |
| Y-c | harmonic truncation residual (k > K) | **C / likely binding** | v99 | v99: Y-norm ℓ¹ in k with weight (1+k)ρᵏ; K = 8 misses 1e-9 targets by 1e5, and K ≈ 20–22 is needed. That target is the old 1e-9 one. Against 5e-7 to 5e-5 the miss is smaller but nonzero. Our orbit is K = 10. |
| Y-d | far wake beyond R = 48 (exterior model W) | E | 714–724, 409/410 | Ω moves 4.5 % from R = 100 to 140 (409/410). That is a model discrepancy, not a residual. The exterior W is a *model* of the far field, and its error relative to true NS must itself be bounded. **No rigorous bound exists.** This is the far-field problem of the earlier ledger (A-far, street, DtN-k0 "highest risk"). |
| Y-e | interval evaluation of Y | M | 82/86 pipelines | dd/arb residual pipeline exists for older discretisations. Not run on this F. |
| Z2-a | ‖𝒜‖_{Y→X} | M (not measured) | — | Cheap: power iteration on 𝒜 with the existing server. **Do next.** |
| Z2-b | rigorous ‖𝒜‖ | M | — | Same enclosure issue as Z0-e. |
| X-a | the far-field exterior in the theorem (u → e₁, 2D wake) | **M, highest risk** | 02 (A-far, DtN-k0, street, WHC), 07, 08, 242, 271, 305, 312 | In the Re 65 / R₀ 300 ledger this was dozens of items. Several are PROVED (G ≤ 5.38, C_U^W ≤ 85, strip A ≤ 10.48, Lemma T). Others are REDUCED or OPEN: the street enclosure U′, the item-4 loop, and the k = 0 DtN. **None of it has been re-derived for the R = 48 coupled F used now.** 840 says "Re 65 constants carried where conservative". That claim needs to be checked item by item. |
| N-a | nonconstant | R once r < ‖ω̄₁‖ | 00 | Trivial once r is small. |
| P-a | write-up, independent rerun, Scott | M | 840 §7 | — |

## What actually blocks the prize, ranked

1. **The exterior / far field (X-a, Y-d, F2).** The near-field NK is well posed only if the exterior is either inside F with certified bounds or slaved through a certified operator. The present Z₀ work (880–889) ignores Γ entirely. Next measurable step: Z₀ with Γ on k ≤ 4. Each DF_true application is about 20 min, so the d = 16 damped Neumann power iteration is about 2 × 16 × 20 min ≈ 11 h per iteration. That is feasible but slow, and needs the W-stage processes alongside the 3.5 GB PC in 6.3 GB.
2. **Rigorous enclosure of the finite-dimensional Z₀ and ‖𝒜‖ (Z0-e, Z2-b).** Power iteration gives lower bounds. A certificate needs either:
   - an interval bound on ‖E^d‖ via an explicit low-rank-plus-small decomposition; or
   - a Gram-based bound: ‖B‖² ≤ λ_max(BᵀGB) via an enclosed eigenvalue of a projected matrix plus a residual tail.

   At N = 2e5 with dense-ish blocks, this needs the big machine.
3. **Residual Y (Y-b, Y-c) against a target set by ‖𝒜‖.** Measure ‖𝒜‖ first (Z2-a). If ‖𝒜‖ ~ 1e3, the 4e-5 coupled residual fails by about 100×. That would force a better coupled orbit and probably more harmonics.
4. **Tail lemma constants at Re 50, K = 10 (Z0-d).** This is cheap analysis plus orbit sups. It decides whether K must grow.
5. **Z₀ for k = 5…10 (Z0-b).** Engineering. Parity extrapolation is probably good enough given the 3.4e-3 margin, but that is unproved.

## Recommended order (cheapest decisive first)
1. **Z2-a:** ‖𝒜‖_X by power iteration on the current server (k ≤ 4). This fixes the Y target. About 1 day.
2. **Z0-d:** Lemma T's β at k₀ = 11 from the orbit sups (C_U, G, s). Paper plus one script.
3. **Y-a/b/c in the X/Y norms of 01:** recompute the residual of the current orbit in ℓ^∞_k(H⁻¹), split into gal, coupling and harmonic tail. Compare with the step-1 target.
4. **Z₀ with Γ on k ≤ 4.** This is the real DF.
5. Only then: the rigorous enclosure design, and the far-field re-certification for R = 48.

If step 1 gives ‖𝒜‖ ≳ 1e3, steps 3–4 will very likely show the current orbit and coupling are not accurate enough. The honest expectation is then a new orbit at higher K and tighter coupling before any rigour work.
