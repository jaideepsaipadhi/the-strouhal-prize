# 736 — What the 14× first-step gain in 735 is: a near-null direction of the disc energy Gram at r = 48, and why it matters for Z₂

## Facts (compat.py, mTc.py)
- **Step-by-step gains** along the top singular vector v of the 1-step map: 14.42, 1.23, 0.99, 0.99, 1.01, 1.01. For a random filled
  input: 0.68, 0.79, 0.85, 0.89, 0.91, 0.93. One shot, then neutral: v is not a growing mode.
- **Not a pivot/fill inconsistency.** Input and output both satisfy the CVEC elimination exactly (z_p = SV·z to all digits).
- **The energy Gram is nearly singular.** The per-m disc mass matrices (the E Gram of disc_norms) have eigenvalues in [1.0e-4, 1.6e3],
  condition 1.6e7. v lives on the last element's dofs (339, 331, 340, 323, …), i.e. on that near-null set: E(v) = 1 while the coefficients
  are O(1).
- One step turns v into a smooth interior field with ψ(R) = 5.9 (m = 1) and E = 208. The exterior-potential proxy m|ψ_p|² goes from
  3.6e-3 to 52.
- Reading: v is a thin vortex sheet inside the last element. Its disc energy is tiny, but it carries circulation and dipole moment that the
  Oseen exterior coupling converts, within one step, into an O(1) potential flow inside the disc. In the continuum that energy sits
  **outside** r = 48, where the disc E does not see it. So the 14× is a norm effect: E is not the energy of the coupled problem.
  Adding the plain DtN term m|ψ_p|² to the Gram does not fix it (gain 17.6), because v's ψ_p is small; the missing energy is in the sheet's
  moments, not in ψ(R).
- Restricting inputs to range(S_{s−1}) changes nothing in principle, because S is invertible. LOBPCG on that restricted generalized
  problem (nst = 8) found only 4.5, an unconverged lower bound, which shows how hard these directions are to reach.

## Consequences
1. **M_T (Lemma S, 704).** m̃ ≤ 18.4 is a valid E-norm bound for the discrete map, and M_T ≲ 59 fits the budget. **No change.**
2. **Z₂ route C (532).** Γ = sup ν∫‖∇Φv‖²/‖v‖² with ‖v‖ = E will pick up the same near-null directions: one step raises E by ~200, so Γ
   could be ~200× the physical value and kill route C (needs Z₂ < 180). Before the dense run, the norm has to be fixed. Options:
   - (a) Use the coupled-problem energy: disc E plus the exterior Oseen energy expressed through the boundary moments (the DtN form of
     the full exterior field, not just m|ψ_p|²). This is the principled fix.
   - (b) Run the whole NK in a norm with a well-conditioned Gram, e.g. vorticity L² (enstrophy). But the stored A Grams are non-symmetric
     (Oseen boundary terms, asym up to 2.2) and indefinite at m ≥ 1, so the V-norm needs its own symmetric Gram from the quadrature.
   - (c) Measure Γ on states one step downstream of arbitrary data (Γ' = sup over v of ν∫_{H}^{T}…/E(S v)). That is not a norm statement
     on its own, but it can be combined with the one-step factor 14.4 explicitly.
   Option (a) is the right one. It changes 704/705's numbers only through m̃, which is already bounded.
