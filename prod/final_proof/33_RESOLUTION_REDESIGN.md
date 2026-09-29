# 33 — Resolution redesign (R0): bases, spatial tail, structured certified inverses

> **REFEREE CORRECTION 2026-09-28** (folded in by 53_HOUSEKEEPING; source: REFEREE_LOG 2026-09-28 overnight). The original text below is NOT rewritten; where it conflicts with this box, **this box governs**. Inline markers `[RC-28: …]` point here.
> 1. (d1): the sign S = +2πx₊/λ is WRONG under spec_core's convention; use S = −(Ω_S/c_s)g(x₁) (35). Harmless inside res_redesign's own model.
> 2. (b′): the threshold is wrong for the sup/Wiener X (37: Λ ≈ 290·C_osc). S3 cost is ~10× optimistic (38). A-block sizing by x̄ counts is invalid (35 §4, 37 §4).
> 3. (a1), (a2), (c) stand as INDICATIVE.

2026-09-27. This file responds to 02 v9 NEW TOP RISK R0. It is a design study.

- **Experiments:** `scripts/res_redesign.py`, with parts `wall`, `wake`, `street`, `diag`, `elem2d` and `tanr`. Each part runs in under 60 s.
- **Model fields, not x̄.** All counts are INDICATIVE.
- **Counting rule:** a count is the number of coefficients needed so that the tail satisfies max|c| < 1e-12 · max|field| (the global max of that harmonic).
- **Scope:** no proof file was edited.

## 0. Verdict

| option | what it buys (measured on model fields) | proof impact | verdict |
|---|---|---|---|
| (a1) radial r-elements (15 elements; walls [1,1.5,2.5,4], then 8-unit elements to 100) | Street harmonics need N_tot = 140–290, against 115–650 for global Chebyshev in ξ. The gain is ×2.6 at k = 25 | none (the basis is computational) | **ADOPT** |
| (a2) angular maps | The current sine map a(ξ) needs Np = 460–600 on the street. A constant or uniform map gives 150–400, **with** (d1). An r-dependent tan map fixes the pure wake Gaussian (Np 67 at every r, against 93–199), but it tilts the coordinate lines across the street and doubles N | none | **Use a mild constant map** (a ≤ 0.5) or uniform θ. **Drop the r-dependent map.** |
| (d1) convective demodulation ω_k = e^{ikS(x)}ω̃_k, with S = 2π x₊/λ_s smoothed | Radial count ×1.3–1.6 lower for k ≤ 8; about ×1 at k = 25. Robust to a 1% street-speed error | **none**: e^{ikS} is unimodular, so every sup-type slot (a, e₀, e, d½, b, n_v, v, …) is unchanged. It is a k-graded phase, so products stay convolutions (e^{ijS}e^{ilS} = e^{ikS}). Fix(S) is fine because S is even in y. Keep it computational: x̄ is **stored** demodulated and **evaluated** physically | optional; adopt for k ≤ 10 |
| (b) spatial tail lemma with a diagonal Neumann series (ν m²/r² dominant) | **fails.** It needs m ≳ \|U\|r/ν ≈ 3e3 at r = 100, i.e. a cell Péclet of 1 | — | reject as stated |
| (b′) localised spatial GP (frozen local drift, as 20's parametrix) on the complement of the Galerkin space | Threshold on the local wavenumber: Ξ(x)² ≳ \|∇Ū(x)\|/(νq). This gives Ξ ≈ 13 near the body and ≈ 1–4 in the far street, i.e. m ≲ 150, N ≲ 150: **the same size as the x̄ basis** | **NEW proof file (34)**: Z₀ for (I−Π)·parametrix·(DF − model). It touches 20, 24, 27 and 15 (the core–tail coupling in Z₀) | **needed in any design**; this is the real proof cost |
| (c) matrix-free / structured certified per-harmonic inverse | Spectral-element static condensation. Element blocks are p_e·Np ≈ 17·351 ≈ 6000 (Fix(S) parity), about 8.6 GB per harmonic; LU about 66 s per k. Certification uses per-element Rump verification plus interface Schur complements of size Np. **About 1e14 flop, ≈ 13 min per k** | changes 22/23/32 (how the certified ‖A_k‖ is produced); norms unchanged | **ADOPT**. FFT diagonalisation is not needed and does not survive the metric/drift |
| (d2) time-domain/Floquet coupled inverse | Avoids the harmonic coupling. It breaks the per-harmonic structure, and the Floquet multiplier bound is itself hard | many | reject |

## 1. Measurements (sandbox, model fields)

**Wall Stokes layers** exp(−(1+i)(r−1)/d_k) plus a smooth outer part, with d_k = √(2ν/(kΩ)) = 0.376 (k = 1) … 0.069 (k = 30):
- A single ξ-Chebyshev series needs **85–99** modes for every k ≤ 30.
- Two elements need 63–86.

**The wall is NOT radially under-resolved by physics.** The 12% angular tail at r < 1.05 on the N72 orbit is most likely contamination: an under-resolved Newton solution's top modes are aliasing debris from the street. The data support this: ‖∂θτ‖_A/‖τ‖_A = 5.3 means an angular scale of about 0.2, which needs Np ≈ 100.

**Wake Gaussian** of angular width s = √(νr)/r, Np needed:

| r | 2 | 5 | 10 | 30 | 60 | 100 |
|---|---|---|---|---|---|---|
| sine map a(ξ), current | 93 | 111 | 131 | 161 | 181 | 199 |
| tan map, ε = 2s | 63 | 67 | 67 | 67 | 67 | 67 |

**Kármán street** (Gaussian cores, σ₀ = 0.4 growing diffusively, λ_s = 9.5, h = 2.6), harmonic k, 2-D counts:

| k | current (ξ-Cheb × sine a(ξ)) N / Np | r-elements, raw N | r-elements + demod N | Np, uniform θ + demod |
|---|---|---|---|---|
| 1 | 115 / 497 | — | — | — |
| 2 | 178 / 531 | 287 (a) | 170–176 | 395 |
| 4 | 276 / 537 | — | — | — |
| 8 | 314 / 575 | 172 | 133–138 | 267 |
| 16 | 410 / 633 | — | — | — |
| 25 | 648 / 681 | 247 | 147–243 | 147 |

(a) At k = 2, the raw element count exceeds ξ-Chebyshev along a single line, because the low-k street is long-wave. Demodulation fixes this.

What these counts show:
- The current basis reproduces the pod fits (N 400–700, Np 300–900). The street model is a fair proxy for R0.
- The single-line `diag` part shows the r-dependent sine map costs radial resolution. Along a fixed θ, ξ-Chebyshev needs only 170–290; the 2-D value of 648 comes from the coordinate lines crossing the street obliquely.
- Model artefacts, discounted:
  - Angular counts of 450–600 at r = 5–15 with clustering maps come partly from the model's upstream tanh envelope.
  - k = 0 at Np = 775 in `tanr` comes from a kink in the model wake term. The pod value for k = 0 is fine (1.5e-5).

**Target resolution (INDICATIVE):**
- N_tot ≈ 250 over 15 r-elements.
- Np ≈ 351 with a constant mild map.
- K ≈ 25.
- Per harmonic, (ψ, ω) on Fix(S) is about 8.8e4 complex values.
- In total that is about **4.4e6 real unknowns**. The current bases need about 2e7, so this is **≈ 5× fewer**.

## 2. Staged plan (recommended)

**S0 (pod, 1 day): confirm R0 on a trusted field.**
- Run a FreeFEM run-D fine mesh (1.4× and 2×). Project its time harmonics k ≤ 25 onto the new basis and measure the tails.
- This replaces the N72-orbit tails, which are contaminated, as the resolution oracle.
- Stop condition: if N_tot > 400 or Np > 500 at 1e-12, stop and reassess.

**S1 (code, about 1 week):** `spec_core_se.py`.
- Radial Chebyshev elements in r: C⁰ plus a flux-matching interface row per element.
- Angular basis: a constant sine map with a ≤ 0.5, or uniform θ. This makes the outer-ring symbol at r = 100 (omann) diagonal in m.
- An optional demodulation phase S for k ≤ 10: the state is stored as ω̃_k, and products are formed in physical space with the phase.
- Reuse the dealias patch (28), with the 3/2 rule in φ and in τ.

**S2 (x̄):**
- Newton–Krylov. GMRES is preconditioned by the per-harmonic exact blocks B_k, factored by static condensation: about 20 min to build, about 1 s per application, about 224 GB for k ≤ 25.
- The inter-harmonic coupling is left to GMRES. The ρ = 1.97 measured in 32 means Neumann fails but Krylov may not.
- Fallback: couple k ≤ 2 on a coarse subspace, 60 × 61 modes, dense (about 2e4 unknowns).

**S3 (certified A):**
- Per-harmonic certified B_k⁻¹ by element-wise Rump verification: about 13 min per k, about 6 h for k ≤ 25, and about 60 h out to K_GP = 287.
- Inter-harmonic contraction: measure ρ_k per k (32 §4, deciding). For the low-k coupling, use a certified coarse-space Schur core.

**S4 (proof):**
- New file 34, "spatial GP": the localised frozen-drift parametrix on (I − Π).
- Updates to 05 (x̄ representation), 22/23/32 (certification pipeline) and 28 (the dealias rule on elements).
- Files 12, 15, 19, 26 and 30 are unchanged. That covers the norms, Lemma GP, Fix(S) and the wall Wiener tail, provided the demodulation stays computational.
- 20 and 24 gain the core–tail Z₀ terms.

## 3. Cost at the target resolution (pod: 128 cores, 503 GB, 0.13 TF measured)

| item | size | memory | time |
|---|---|---|---|
| per-k element LU (parity) | 15 × 6000² | 8.6 GB | 66 s |
| all k ≤ 25 stored | — | 224 GB | 30 min |
| certify k ≤ 25 | 1e14 flop per k | 30 GB working | ≈ 6 h |
| certify 26 ≤ k ≤ 287 (middle band) | same | streamed | ≈ 60 h (coarser Np at high k could cut this) |
| dense coupled core (for comparison) | 4.4e6² | 150 TB | ✗ |

## 4. Risks and honest verdict

1. **Low-k inter-harmonic coupling (32: ρ = 1.97 at N20/K4).** No dense coupled core fits at the new resolution: k ≤ 2 alone is about 3.8e5 real unknowns, i.e. 1.1 TB. Closing this needs a certified coarse-space Schur core whose remainder contracts. **Unmeasured. This is the deciding risk.**
2. **File 34 (the spatial tail) is new mathematics** of GP's difficulty, localised in space. Without it no finite core closes Z₀, in any design.
3. The model-field counts may be optimistic by about 1.5×, because the real near wake has shear-layer roll-up. S0 settles this.

**Verdict.**
- The bases can be fixed cheaply: about 5× fewer unknowns, and per-harmonic certification becomes routine on the pod.
- The dense plans are dead in every variant.
- PPL 010 at Re = 65 on this pod is **feasible only conditionally**. It needs (i) S0 to confirm N ≲ 300 and Np ≲ 400, (ii) a measured low-k contraction < 1 with a coarse core, and (iii) file 34.
- My estimate is about 25–35% overall on this hardware. Item (1) is the likeliest killer. Measure it first, with ρ_k per k at the new basis, before building S1 in full.
