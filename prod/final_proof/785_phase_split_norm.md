# 785 — Taking the 1e3 out of b: a rank-one split of the NK norm along the phase pair

Setting (784). The Schur operator I − Ψ' has a near-null right vector v ≈ ẏ and left vector w with
cos(w, v) = γ ≈ 7e-4 in the physical norm ‖·‖₀. Bordered with unknown Ω, column c_Ω ∝ v, and phase row ⟨ℓ, ·⟩,
the inverse acts on a residual r = (r_Y, r_ℓ) as

  A r = P r_Y + v·(w·r_Y)/(w·v) + (Ω-part),   P := the inverse on the complement {w·x = 0}.

So the 1e3 arises only through the scalar (w·r_Y)/(w·v). Its size is |w·r_Y|/(γ‖w‖₀*‖v‖₀), and γ⁻¹ multiplies only
the w-component of the residual, never the whole of it.

Norm choice. Use on the residual (Y) side
  ‖r‖_R := max(‖r‖₀, κ |w·r| / (γ‖w‖₀*))   with κ ≥ 1,
and on the solution side the original ‖·‖₀. Then
  ‖A‖_{R→0} ≤ ‖P‖ + ‖v‖₀/κ + (Ω-part),
with no γ⁻¹: the phase factor has been moved into the residual norm. The price appears in the two residual-side
quantities:
  Y_R = max(Y₀, κ|w·r_orbit|/(γ‖w‖*)) and Z₂ measured into ‖·‖_R.
For Y_R this is harmless exactly when the orbit residual has small phase content, |w·r_orbit| ≲ γ Y₀ ‖w‖*. That
is a single, computable scalar.

Why that is plausible. The orbit was converged by Newton (gal_newton) with its own phase condition. The phase
content of the residual is the period error (dT/dΩ × the residual's projection onto the period-sensitivity
vector), and Newton drives that component hardest because the Jacobian is smallest there. The true check is the
number |w·r| / (‖w‖* Y₀), to be compared with γ ≈ 7e-4.

Z₂ in ‖·‖_R. The quadratic term B(x, x) of the period map along the solution, projected on w. Physically: how a
perturbation of size ε changes the period at order ε². The scale is ‖∂²T/∂x²‖·‖w‖*. This is also a single
functional, bounded through the adjoint (psi_adj) applied to second-order disc responses; no full Z₂ is needed in
that component.

What is needed numerically (all three are Schur-level and use existing adjoint tools):
1. w: the left null vector of I − Ψ' at μ = 1. Inverse iteration on (I − Ψ')ᵀ with the deflated Neumann solver,
   started from E's left vector for 0.957, restricted to Y.
2. |w·r_orbit|: one inner product with the orbit's Schur residual r = Ψ(Y*) − Y* (one psi_fwd at the orbit).
3. The w-component of Z₂: the second variation along a handful of directions.

This replaces "b gains 1e3" by "Y and Z₂ each gain one scalar check in the phase direction".
