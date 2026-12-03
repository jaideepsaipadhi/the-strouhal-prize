# 727 — Discrete adjoint of the disc SDC step (done, validated)

`disc_stepT(st, xre, xim)` in `scripts/a412/cdisc/libdisc.c` applies S_st^T in place, where S_st is the linear part of
`disc_step(st)` (Radau/Lobatto SDC, M nodes, K sweeps, Oseen exterior coupling, CVEC pivot elimination).  The adjoint is
taken w.r.t. the real inner product ⟨a,b⟩ = Re Σ conj(a_i) b_i on the full complex nb×NM state.

Construction
- Per-m block operators (Fimp, implicit_d, and the post-solve of Fexp: Tt → band Cholesky solve → Sherman–Morrison → fill)
  are materialised once as dense real nb×nb matrices by probing (unit vector in every m at once; affine node data zeroed and
  the zero-input response subtracted).  Memory ≈ 62 MB per operator family member (nb=345, NM=65).
- The m-coupling part of Fexp is transposed by hand: Bd profiles → (ω, ω_r) curl combination → c2r with the i m/r factors →
  pointwise products with the base-flow harmonics → r2c/NTG → Pw projection, plus the Oseen ±1 m-coupling through LRg.
  FFT transposes: r2c^T(g) = c2r(g′) with g′_0 = Re g_0, g′_m = g_m/2; c2r^T(f)_m = r2c(f)_m·(1 if m=0 else 2), real at m=0.
- SDC sweep: reverse-mode over predictor + K sweeps (LIn/NEn accumulated in descending node order, Q/QD/QE transposed).
- Unsupported (exits): FREE0, M0S, M0Q, NF/FSTEP forcing, SPONGE, NONLIN — none is used by the production Ψ config.

Validation (`tadj.py`, `tadj2.py`): component checks Fimp, Fexp, implicit_d all ≤ 4e-13 relative (Fexp at m=0 is
round-off-zero).  Full step ⟨S x, y⟩ vs ⟨x, S^T y⟩ at st = 0, 7, 163: relative 3e-13 … 2.5e-12, random and smooth data.
Note `disc_begin` applies fill() (pivot reconstruction); the validated map is the raw step on the full vector — on filled
states the composite is S∘Fill, whose adjoint is Fill^T∘S^T (Fill is per-m, trivial to add when needed).

Cost: 2 s one-off materialisation, then ≈0.3 s per adjoint step (2 threads), comparable to a forward step.  This is the
disc half of the dense forward+adjoint data needed for b, M_T, Z₂ (Φ*, Γ*), Y₀ = ‖AF‖ and the Z₁ tails (doc 725).
Next: the strip (libstrip) adjoint, then the coupled per-step adjoint Ψ* through cplstep's interface maps.
