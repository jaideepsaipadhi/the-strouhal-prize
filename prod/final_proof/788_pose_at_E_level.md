# 788 — No Schur-level phase vector is needed: pose the bordered NK at the E level, where the phase pair is in hand

783 shows that NK on (I − E) (extended state (Y, c)) and NK on (I − Ψ') (Schur, Y only) are equivalent. 785's
rank-one split of the residual norm only needs *some* exact left/right pair of the operator that is actually
inverted. At the E level that pair exists and was computed in 744:
- right v_E (0.9574 eigenvector of E), left w_E (Eᵀ Arnoldi, matched to 1e-13);
- restricted to the admissible space (frozen strip rows and Im(m=0) removed, 754).

Their cosine in the extended NK norm of 750 (enstrophy + 0.1·energy on Y, z0 × 0.25, F × 0.05, GK × 2.6e-4):
**γ_E ≈ 2.6e-4** (784's weighted column). Plain packed coordinates give 5.4e-5.

The bordered system at the E level:
  [[I − E, c_Ω], [ℓᵀ, 0]] with c_Ω = ∂E/∂Ω applied to the orbit (one linear period with the base forcing
  differentiated in Ω, 757) and ℓ = w_E (optimal) or the Y-part phase condition of 154.
The split residual norm ‖r‖_R = max(‖r‖, κ|w_E·r|/(γ_E‖w_E‖*)) then removes 1/γ_E from b exactly as in 785, with
both scalar checks now E-level inner products against a vector already on disk (/tmp/floqcT_vecs.npy, column of
0.9574).

What 786 actually showed. The Schur projection of E's left vector is not Ψ''s left vector (‖Ψ'ᵀw_Y‖ = 87), because
the projection is exact only at μ = 1. That is irrelevant once the NK is posed at the E level, and no inverse
iteration on Ψ' is required.

Still needed:
1. The extended orbit residual r_ext = (Y-residual, record residuals) in the E-level variables. The current Y
   budget (5.5e-5, 742) is the disc residual against W. The record residuals are zero for a model-consistent
   orbit, so r_ext ≈ (r_Y, 0), and w_E·r_ext = w_{E,Y}·r_Y. That needs r_Y as a vector, which means the
   residual field of 742, projected into the disc basis.
2. c_Ω (757), then w_E·c_Ω, which sets the bordered pivot.
3. Z₂'s w_E component.

Practical note from 787: for these inner products a Ψ or E application only needs the Picard records to ~1e-6,
not 1e-11, which is ~7 periods instead of 16 (≈ 5 min per Ψ application now).

## 788b — How to get w_E · r_Y: one adjoint period paired with the space–time residual
The disc residual of the orbit is a space–time field, the strong vorticity residual r_w(r, θ, t) of yest48h.py
(742's Y). Its effect on the period map is r_Y = ∫₀ᵀ U(T, s) Π R(s) ds, with U the linearized coupled propagator
and Π the projection into the disc basis. Hence

  w_E · r_ext = ∫₀ᵀ (U(T, s)ᵀ w_E) · Π R(s) ds.

The left factor is **one adjoint period** seeded with w_E (period_adj, with the step-wise adjoint disc states
recorded: the per-step bars `yb` inside period_adj's loop). The right factor is the residual sampled at the step
times and projected with the disc mass matrix. Cost: one adjoint period (≈ 2–3 min after 787) plus 164 residual
evaluations (yest48h's fields_at on the quadrature radii). This gives the exact phase content of the orbit
residual, which decides whether 785's split norm costs anything.

Interpretation, for the record: U(T, s)ᵀ w_E is the period-sensitivity field (how a vorticity perturbation
injected at time s shifts the phase at T). The scalar is the phase drift that the orbit's residual induces over
one period. It is the same quantity as the sensitivity of the Strouhal number to the residual, which makes it
a natural statement to certify.
