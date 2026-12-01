# 684 — Re-check against 530: the HB time tail also hits the LINEAR certificate; 680.B was too optimistic

530 measured, on the R48M176 orbit, that the Fourier-in-time operator's tail coupling is ε_t(K) ≈ sup S_eff|U|²/(ν′K²Ω²):
2.0 at K = 10, 0.78 at 16, 0.35 at 24, 0.16 at 36. Non-resonant high-k directions give ε_t ~ 5/k. ε_t = 0.02 needs K ≈ 100.
That is a property of the LINEAR operator 𝔏, so it applies to the HB certificate of b as much as to NK.
- 680.B's claim "the time tail |k| > K is a resolvent bound, no certificate" is wrong at K = 10. The tail is not a small
  perturbation until K ~ 50–100.
- 680.A (geometric decay of A_q in q) is a statement about the base flow's harmonics. It is correct, but it does not
  control the tail, which comes from ∂ₜ being skew (high harmonics decay only through resonance), not from A_q.
- With K ~ 50–100 the block-tridiagonal LDL (680.B) costs (2K+1)·4n³/3 ≈ 100–200 × (n = 6e3: 3e11) ≈ 3–6e13 flops,
  i.e. hours. That is no cheaper than the dense propagator.
- 683 option 2 (HB-form NK) is killed for the same reason (it is literally 530's verdict).

**So the near-body certificate is irreducibly a time-integrated object.** The cheapest rigorous form is the dense
near-body propagator Ψ_in (disc + near-wake strip, n ≈ 6e3, ~6 h here), with a validated linear-ODE error bound.
Lemma P is then unnecessary: b comes from σ_min(I − Ψ) directly. The mathematical reductions that stand:
far field slaved (660–664), one-way cut at x ≳ 100 (657/662), truncation tail (668–669), m_N(r) ~ 4r,
mean-flow critical structure (675/678). The near-body ~6e3-dim period map is the floor.
