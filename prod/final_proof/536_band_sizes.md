# 536 — Sizes of the Stokes-spectral band and buffer (535), measured on gal's radial basis; what that implies for the validated computation

## Stokes eigen-counts per m (RO = 48 export: 177 radial dofs, m ≤ 256; generalized eigenproblem A_m (‖ω‖²) vs M_m (‖u‖²); `stokes_count.py`)
| m | #λ ≤ 100 (κ ≤ 10) | #λ ≤ 400 (κ ≤ 20) | of 177 |
|---|---|---|---|
| 0 | 126 | 162 | 177 |
| 32 | 116 | 156 | |
| 96 | 91 | 138 | |
| 176 | 66 | 120 | |
| 256 | 44 | 102 | |

- Real dimension inside this basis: **4.2e4 at κ ≤ 10 and 6.8e4 at κ ≤ 20**.
- The Weyl counts for the full annulus are 5.8e4 and 2.3e5. The shortfall is truncation by the basis itself: at m = 256 there are still 44 (or 102) band
  modes per m, and at m = 0 the band already uses 126 of 177 radial dofs.
- **The band, κ_c = 10, needs m up to about κ_c·r_max ≈ 480 and about 150–200 radial dofs. The buffer, κ_c′ = 20, needs m up to about 960 and about 300 radial dofs.**
  gal's basis covers neither.
- λ_min ≈ 0 for m > 0. With the m0free/natural outer condition, harmonic fields have ‖ω‖ ≈ 0, so there is no Poincaré floor. This is harmless:
  the tail is defined by λ > κ_c², and these modes sit in the band.

## Cost on this machine (2 cores, 7 GB)
integ6c at MM = 256, nb = 177: 190 s per period. The buffer space (MM ≈ 960, nb ≈ 300) is about 4× the m-modes and about 3× the banded work per m,
so **30–60 min per period** before interval arithmetic. Lanczos for ‖P_{N′∖N}MP_N‖ and the top eigenvalues for b, Γ and Φ* is about 20–40 periods
each, i.e. **tens of hours**, then about 10× more for intervals. **This is beyond this container. It is a workstation or cluster job.**

## Cheaper alternative band: the unstable subspace of the symmetric part (adaptive, about 1e4)
Replace the global Stokes cut with the spectral cut of the **symmetric form** q(y) = (ν/2)‖∇y‖² − ∫(1 + θ)S_eff|y|². The band is the span of its
eigenfunctions with eigenvalue ≤ ρ‖y‖². On the complement, min–max gives ⟨Ly, y⟩ ≤ −ρ‖y‖² directly. That is Lemma 1 with the strain localized,
not globalized.
- The semiclassical count is ≈ (2/4π)∫(2(1 + θ)S_eff/ν + 2ρ/ν)dx. This is the adaptive count of 530/534, **≈ 1.2e4 at ρ ≈ 0, growing with ρ·|Ω|/(πν)**.
- **Catch:** a large ρ, needed to beat the creation term, re-globalizes it. ρ = 1 adds about 2·|Ω|/(4πν) ≈ 2.9e4. So the band is ≈ 4e4, comparable
  to the Stokes cut but better shaped: fine near the body, coarse in the far field.
- Eigenvalue enclosures for q are a standard rigorous tool (Lehmann–Goerisch, Plum). They are a symmetric problem and cheaper than time integration.

## Status
All NK constants are estimated inside the closable regime (534/535). The rigorous program is now explicit:
1. a band of about 4e4 (adaptive symmetric cut), certified by eigenvalue enclosures;
2. a buffer of about 2e5;
3. a validated integrator on the buffer;
4. Lanczos plus validation for b, Γ, Φ*, the leak and ε_buf;
5. the near-wall commutator constant C_bdry (535, Lemma 2), which is analysis.

Items 2–4 are cluster-scale. Item 5, and the rigorous statements of Lemmas 1–2 with the adaptive cut, can be done on paper.
