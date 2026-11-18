# 408 — Where the continuum residual of the Re = 50 orbit lives (R = 140, 14,10,48,10)

strongres3.py (weak L² residual mod gradients, test functions vanishing at r = RMAX, i.e. residual restricted to r ≤ RMAX), Ns = 1000:

| r ≤ | in-space ‖PF‖ | angular tail |m| > 48 |
|---|---|---|
| 5 | 1.0e-5 | 2.1e-7 |
| 20 | 2.4e-3 | 7.9e-3 |
| 50 | 3.0e-2 | 3.0e-2 |
| 100 | 7.5e-2 | 4.9e-2 |
| 140 (full) | 9.8e-2 | 7.5e-2 |

Time-harmonic tail (|k| > 10): 1.5e-7 everywhere. **K = 10 is enough.**

**Diagnosis.** The residual is the far wake under-resolved by the polar basis. The wake's angular half-width is ≈ √(ν/x) (0.045 at x = 20, 0.02 at x = 100), so a
global Fourier-in-θ basis needs M ≈ (5–10)·π/√(ν/x): ≈ 350 at r = 20 and ≈ 800 at r = 100 for spectral accuracy, plus matching radial resolution of the street wave.
The near field (r ≤ 5) is already at 1e-5 with M = 48.

**Levers for items 1–2 (orbit resolution and certified residual):**
1. **Wake-adapted representation beyond r_m ≈ 15–20:** similarity variable η = y/√(νx) (Hermite in η, ~30–40 modes, x-uniform), log x (Chebyshev) and Fourier in t,
   glued to the polar spectral near field on r ≤ r_m. Angular cost then stops growing with r. This is the "wake-adapted far field" direction of the lost Oct 7 Re 50 series.
   Engineering-heavy (a new basis and interface rows in gal), but it attacks exactly the measured error.
2. **r-dependent angular map** (sine map θ → θ̃ with a(r) = 1 − δ(r), Sept round 3): keeps the polar code but concentrates modes in the wake sector. Gain ≈ ×4–8 in M.
   Tried in Sept (C group): integration failed on bookkeeping, not on the idea.
3. **Lower R₀ further** (404 floor ≈ 85–90): the residual grows with r, so R₀ = 100 is already the main saving. Going to 85 gains ~10–15 % in residual.
4. Street-phase factoring per harmonic (v100), radially: already identified, so radial refinement is not the bottleneck.

**Recommendation:** lever 2 first. It is cheaper to build on the existing gal code and probably gives ×4–8 in M. Measure ‖PF‖ against M with the map before deciding on lever 1.
