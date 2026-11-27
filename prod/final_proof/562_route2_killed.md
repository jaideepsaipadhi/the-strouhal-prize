# 562 — Route 2 of 561 killed: the far-wake residual projects onto the Hopf amplitude mode at O(1). Disc runs cannot be rescued by a small ⟨a*, residual⟩.

## Test (ovl.py; Krylov left Ritz vector of μ_a = 0.865 in the RO = 48 model, G-orthonormalized)
- **Residual proxy:** the half-period state at RO = 48 minus the RO = 36 state, the latter continued harmonically beyond r = 36 (its exterior
  potential, consistent with ext), both projected to m ≤ 96. Its size is |r| = 0.53, i.e. **6.9% of the state.** That exceeds the r < 20 figure
  of 560/561 (2.4%) because it includes 20 < r < 48.
- Amplitude-mode coefficient per unit field norm:

| field | \|amplitude coefficient\|/\|field\| |
|---|---|
| residual proxy | **0.77** |
| a generic smooth state (the RO = 48 state itself) | 0.40 |
| Krylov start vector V₀ | 1.17 |

**The far-generated residual is not orthogonal to the amplitude mode.** It is as aligned as a generic field. The near-body localization of a* does
not suppress it: the residual has a large near-body component (the m = 0 interior swirl, 561).
- Caveats: the left Ritz vector is approximate (k = 13), and the proxy is crude beyond r = 36. But an O(1) ratio against an O(1) generic ratio
  leaves no room for the ≥ 10× suppression that route 2 needed.

## Decision
**Route 1: coupled gal + W linear runs for every band column (560).** The W linear stepper is now the unavoidable build.

## What the W linear stepper must be (design notes)
- W is currently a **frequency-domain** solver: steady k = 0 mean plus harmonics in wake coordinates (s = ln x, η = y/√(νx)), Chebyshev × Chebyshev,
  vorticity–stream function (w_s1–w_s3). A linear **time-domain** stepper on W's grid is a new code.
- It linearizes about the orbit's W fields (the mean plus the a_k harmonics in w.npz) with the same IMEX/SDC structure as integ6c (H = 0.1, M3K3).
- **Coupling to the disc** through the overlap annulus (W starts at X0 = 36, gal ends at 48). Interface data:
  - disc → W: inflow vorticity at X0 and lateral data;
  - W → disc: its Biot–Savart (source) field inside the disc, which is the 560 feedback;
  - this is the same exchange as couple.py's nonlinear coupling.
- **Extent:** x ≤ 500 (558, k ≠ 0 decay) plus A2 beyond. Strip |η| ≤ η_max.
- Since W is spectral (Chebyshev), its per-step cost is dense small blocks. It should be comparable to or below the disc's ≈ 25 s per half period.
