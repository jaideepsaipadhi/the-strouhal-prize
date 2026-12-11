# 831 — Space-time NK, first probe: two infrastructure blockers before any budget number

Route chosen: space-time NK on the gal harmonics (830). First measurements on the production orbit (n = 573,643):

1. **Cheap preconditioner, GAL_PC_BM=0 (0.7 GB), is far from contracting.** Arnoldi on T = I − P·J (starn.py, 80 steps, about 3 s per step):
   - every Ritz value has |λ| > 1;
   - the top ones are 142, 142, 118, 118, 94, 94, 81, 81, … in complex pairs;
   - the count above 1 grows one per step.
   Dozens to hundreds of eigenvalues are above 1, so deflating a few modes will not turn P into a contracting linear 𝒜.
2. **The strong preconditioner does not fit.** The bm=1 Oseen PC is modelled at 7.6 GB in f64. In f32 it was OOM-killed on this 8 GB box. That is the PC gal_newton converged with, in 38 GMRES iterations.
3. **No transpose of gal_jac.** jac_action is forward only. Every operator *norm* in the budget needs Aᵀ-type products:
   - β = ‖DF⁻¹‖ or Z₁ = ‖I − 𝒜·DF‖ (GKL / Lanczos);
   - the 827-style KW certificate.
   Forward-only Krylov gives eigenvalues, not norms.

What the space-time route needs before it can produce Y, Z₁, Z₂:
- (a) **A transpose action** Jᵀw. The cleanest way is a hand-derived adjoint of gal_jac._lin_momentum plus the DtN and phase rows, checked by ⟨Jv, w⟩ = ⟨v, Jᵀw⟩ on random pairs. A JAX port of jac_action is the alternative. Either way it is a real build, though bounded: _lin_momentum is about 55 lines.
- (b) **A contracting approximate inverse in about 6 GB.** Options:
  - a bm=1 PC on a machine with ≥ 16 GB;
  - 𝒜 = a fixed-degree GMRES polynomial in P·J, built once and frozen, which makes it linear. Degree ~40 from the gal_newton history, so each 𝒜 application costs about 40 J + 40 P ≈ 2–3 min;
  - a recycled deflation space (GAL_DEFL_SAVE) combined with P.
- With (a) and (b), Y = ‖𝒜R‖, Z₁ via GKL on I − 𝒜J, and Z₂ via the exact bilinear form, all in a chosen weighted norm. Each GKL step costs a few minutes, against the Floquet route's 75.

Recommendation: build (a) first, since it is self-contained and needed by every variant, then try the frozen-GMRES-polynomial 𝒜 for (b).
