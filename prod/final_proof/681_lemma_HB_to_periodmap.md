# 681 — Lemma P (proved): the period-map b from the harmonic-balance inverse, with explicit constant

**Setting.** X a Hilbert space, A(t) T-periodic, generating the evolution U(t,s) (t ≥ s), Ψ = U(T,0).
𝔏v = v′ + A(t)v on L²_per(0,T; X), assumed invertible. Put M_ε = sup_{0≤t≤ε}‖U(t,0)‖ and
M = sup_{ε≤t≤T}‖U(T,t)‖.

**Lemma P.** For every 0 < ε < T,
  ‖(I − Ψ)⁻¹‖ ≤ 1 + M·M_ε·‖𝔏⁻¹‖ / √(ε(T − ε)).

*Proof.* Fix x ∈ X and set g(t) = ε⁻¹·1_{[0,ε]}(t)·U(t,0)x, so ‖g‖_{L²} ≤ ε^{−1/2}M_ε‖x‖. Let v = 𝔏⁻¹g, the unique
periodic solution. By Duhamel on [0, ε]: v(t) = U(t,0)v(0) + ∫₀ᵗ U(t,s)ε⁻¹U(s,0)x ds = U(t,0)(v(0) + (t/ε)x), so
v(ε) = U(ε,0)(v(0) + x). On [ε, T] there is no forcing, so v(T) = U(T,ε)v(ε) = Ψ(v(0) + x).
Periodicity v(0) = v(T) gives (I − Ψ)v(0) = Ψx, i.e. v(0) = (I − Ψ)⁻¹Ψx. Hence (I − Ψ)⁻¹x = x + v(0).
For every t ∈ [ε, T], v(0) = v(T) = U(T,t)v(t), so ‖v(0)‖ ≤ M‖v(t)‖. Square and average over [ε, T]:
‖v(0)‖ ≤ M(T − ε)^{−1/2}‖v‖_{L²} ≤ M(T − ε)^{−1/2}‖𝔏⁻¹‖ε^{−1/2}M_ε‖x‖. ∎

**Numbers.** T = 16.4, ε = 1: √(ε(T − ε)) = 3.92. With M_ε ≤ e^{sε} (energy bound over the short window,
s = sup of the symmetric part of −A, near-wall strain ~2: M_ε ≤ 7.4 crude, ≈ 1.1 measured) and M the transient
propagator bound (measured bump ≤ 1.16, 609):
  b ≤ 1 + (1.16·1.1/3.92)·‖𝔏⁻¹‖ ≈ 1 + 0.33‖𝔏⁻¹‖  (𝔏⁻¹ in time units; ‖𝔏⁻¹‖ ~ b·T/… is the HB certificate).
**What Lemma P needs as rigorous inputs:** M and M_ε as certified propagator bounds. Short-window M_ε is easy
(energy/Gronwall over ε, or ε → 0 with a smoothing version). M (sup over most of a period) is a transient-growth
bound. Note M ≤ ‖U(T,t)‖ is itself controlled by the HB inverse through the same Duhamel argument with a
forcing window at t, so a bootstrap of Lemma P closes it with an extra ‖𝔏⁻¹‖ factor if a direct bound is not at hand.
This removes the dense monodromy entirely: b follows from the block-tridiagonal HB certificate of 680.B.
