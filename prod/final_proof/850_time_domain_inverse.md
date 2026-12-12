# 850 — Math attack on 𝒜: the inverse should be built in the time domain; harmonic truncation is spectrally small

## The diagnosis (848–849) in operator form
J_K = Π_K (Ω B ∂_θ + L(θ)) Π_K on trigonometric polynomials of degree ≤ K = 10 in θ (spatial Galerkin unchanged), bordered by the Ω column and the phase row. The PC is P = D⁻¹, where D is the k-diagonal part (time-mean coefficients). So
  PJ = I + D⁻¹C,  C = k-coupling through c_j, j ≠ 0.
The coupling is not small in the relevant norm. ‖c₁‖/‖c₀‖ = 0.10, but D⁻¹ carries the Floquet amplification (σ up to ≈ 666) on a few slow directions, and also large gains along the whole resonant band. So ‖D⁻¹C‖ ≫ 1 and the spectrum winds around 0 (849). No block-in-k inverse can fix this: the coupling has to be treated exactly.

## Lemma A (harmonic truncation error)
Let S be the exact periodic inverse of 𝓛 = ΩB∂_θ + L(θ) on all θ-frequencies, bordered the same way (it exists iff 1 is a simple Floquet multiplier, which is the nondegeneracy that NK needs anyway). Put 𝒜 := Π_K S Π_K. For v ∈ V_K we have ∂_θ v ∈ V_K, so J_K v = 𝓛v − (I−Π_K)Lv, and
  𝒜 J_K v = Π_K S 𝓛 v − Π_K S (I−Π_K) L v = v − Π_K S (I−Π_K) L Π_K v.
Hence
  **Z₁(𝒜) = ‖Π_K S (I−Π_K) L Π_K‖.**
This is exact. Z₁ contains nothing of the Floquet amplification *except* through the cascade below.

## Why that is small (heuristic estimate, to be made rigorous with the c_k tail)
(I−Π_K) L Π_K only maps band K−j+1..K to band K+1..K+j, through c_j. Orbit harmonic norms (R48M176d, Ω = 0.3832):

| k | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| ‖c_k‖ | 4.04 | 0.40 | 0.079 | 0.030 | 6.4e-3 | 2.0e-3 | 6.6e-4 | 2.0e-4 | 5.3e-5 | 1.3e-5 | 2.9e-6 |

For a forcing f at frequency K+1, S f = S̄_{K+1} f + (cascade). Each step down one band multiplies by about ‖c₁‖·‖∇‖/(kΩ) ≈ 0.1–0.3 for k ≥ 4, because the high bands are non-resonant (|ikΩ| dominates). The Floquet gain (≤ 666) is reached only after about K − 2 such steps. So Z₁ ≲ 666 · Π_k (0.1–0.3) ≈ 666 · 10⁻⁶ – 10⁻⁸. That is the same mechanism that makes c_k decay about 4× per harmonic.

**Conclusion: with the exact periodic inverse, Z₁ is a truncation quantity, not an O(1) obstruction.** The wall is computational: we have to apply S.

## Realising S without k-coupled factorisations: periodic time stepping
S f = Fourier coefficients of the periodic u solving Ω B u_θ + L(θ)u = f(θ):
1. Particular solution: march one period from u(0) = 0. Crank–Nicolson needs the factorisation of (B/Δθ + ½L(θ_n)).
   - Fully implicit with varying L means one LU per step, which is too costly.
   - **IMEX instead:** factor B/Δθ + ½L̄ once (mean flow, the PC's own k = 0 machinery, about 0.5 GB f32). Treat L(θ) − L̄ (the c_{j≠0} advection, ‖·‖/‖c₀‖ ≈ 0.1) explicitly.
2. Periodicity: solve (I − Φ) u₀ = u_p(T) by GMRES in **spatial** dimension n/21 ≈ 27k. Each Φ-matvec is one homogeneous period march. Viscous damping clusters spec(Φ) at 0, so the iteration count ≈ #multipliers with |μ| ≳ 0.1: tens, not thousands. The large Floquet σ's are exactly the near-1 multipliers. These can be deflated explicitly, because Arnoldi on Φ in 27k dimensions is cheap.
3. The phase/Ω border by a 1×1 Schur complement, as in the PC.

Error of the realisation against S: CN on a periodic forcing at frequency kΩ has transfer (2/Δθ)tan(kΩΔθ/2) in place of kΩ, so the relative error is ≤ (kΩΔθ)²/12, **uniformly in the spatial stiffness** (λ ≥ 0 cancels). With N = 200 steps per period: 8e-5 at k = 1 and 0.8% at k = 10. The explicit part adds an O(Δθ²) consistency error and needs a stability check (CFL on the fluctuation velocity only).

Memory: one spatial LU (≈ 0.5 GB) + a few period-length state arrays (200 × 27k × 16 B ≈ 90 MB) + a Krylov basis in 27k dims. **This fits the box with room to spare.** The production J, Jᵀ, Γ, Γᵀ stay as they are.

## What has to be checked next, in order
1. Explicit-fluctuation CFL: max |u − ū| against the local grid spacing. This fixes N per period.
2. Build Φ from the gal spatial operators: per-θ L(θ) from the k-blocks of J (synthesis in θ), plus the mean factor.
3. Spectrum of Φ: confirm the cluster at 0 and count |μ| > 0.1.
4. Measure Z₁ = ‖I − 𝒜·DF_true‖ by random-start GKL, with the coupled Γ included (846–847).
