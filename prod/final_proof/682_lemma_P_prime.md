# 682 — Lemma P′: removing the long-time propagator bound M from Lemma P (at a price)

Lemma P (681) needs M = sup_{t≥ε}‖U(T,t)‖, a transient-growth bound over most of a period. Here is a version
that needs only the short-window M_ε and energy constants.

**Lemma P′.** Let V = H¹-type space, H = L², with Re⟨A(t)w, w⟩ ≥ ν‖∇w‖² − s‖w‖² (s = sup of the symmetric
production/strain part) and ‖A(t)w‖_{V′} ≤ a‖w‖_V. Let L₂ = ‖𝔏⁻¹‖_{L²→L²}. Then with v, g as in 681
(‖g‖ ≤ ε^{−1/2}M_ε‖x‖):
- energy: ν‖∇v‖²_{L²} ≤ ‖g‖‖v‖ + s‖v‖² ≤ L₂(1 + sL₂)‖g‖²;
- equation: ‖v′‖_{L²V′} ≤ ‖g‖ + a‖v‖_{L²V};
- Lions–Magenes trace, averaged in τ: sup_t‖v(t)‖² ≤ T⁻¹‖v‖²_{L²} + 2‖v‖_{L²V}‖v′‖_{L²V′}.
Hence ‖(I − Ψ)⁻¹‖ ≤ 1 + ε^{−1/2}M_ε·Φ(L₂), with Φ(L₂) ≈ √(2a)·L₂·√((1 + sL₂)/ν)/√L₂ … to leading order
**Φ(L₂) ≈ L₂·√(2as/ν)** for sL₂ ≫ 1. ∎ (Each step is elementary; the constants are explicit.)

**Comparison.** Near-wall strain s ≈ 2 (wall vorticity ~4 at Re = 50), ν = 0.04, a ≈ 1:
Lemma P: b ≤ 1 + 0.33·L₂ (needs M ≈ 1.16).
Lemma P′: b ≤ 1 + (ε^{−1/2}M_ε)·10·L₂ (needs nothing else). That is ~30× looser, because the energy method charges the
wall strain over the whole period, which the actual dynamics does not do.
With L₂ ~ b_meas·T/… the loose version breaks the budget. **So Lemma P with a certified M is the route.**

## Certifying M without a dense monodromy
M = sup_t‖U(T,t)‖ is a norm of propagators: max over t of the largest singular value of a time-T−t solution operator.
By the same block structure as the HB certificate (680.B), ‖U(T,t)‖ ≤ s₀ is equivalent to positive-definiteness of
s₀²I − U*U, and U = (product of CN step matrices). Its norm can be certified by power iteration on U*U (upper bound
via a few Lanczos steps + residual bound, Kahan), which needs only forward/adjoint solves of the near-body model,
O(10²) of them, not O(n). That costs ~minutes per t, at a handful of t values plus a Lipschitz-in-t argument.
Rigorous Lanczos upper bounds need the residual of the extremal Ritz vector and a gap estimate (Kahan–Parlett–Jiang):
standard, and cheap at this size.

## Correction (same day) to the last section
Lanczos/power iteration on U*U gives LOWER bounds on ‖U‖. Kahan-type residual bounds certify that SOME eigenvalue is
near a Ritz value, not that the extremal one has been found. An UPPER bound on ‖U(T,t)‖ needs either the inertia of
s₀²I − U*U (dense U: the monodromy cost again) or a product of certified per-step norms (sparse: ‖L⁻¹R‖ ≤ σ iff
R*R − σ²L*L ≼ 0, an inertia test). The per-step route multiplies 128 factors and reproduces the crude e^{sT}.
**So M is not cheaply certifiable as claimed.** Status: Lemma P is proved; its input M is the open item, and P′ is
too loose. Options: (i) certify M on a dense near-body propagator at a few t, which is the cost we wanted to avoid but
only for 2–3 values of t, each one dense product; (ii) find a Lyapunov-type weighted norm in which the near-body
propagator is contractive (then M ≤ norm-equivalence constant). (ii) is the mathematical route, and it is the same
object as a "good norm" for the slow-pair complement.
