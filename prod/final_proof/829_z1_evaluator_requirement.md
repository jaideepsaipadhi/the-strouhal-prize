# 829 — Audit of Z₁ under defect correction: the accuracy wall moves to the DF evaluator, it does not disappear

815 claimed that defect correction "removes the Kelvin accuracy requirement". That is only half true.

With 𝒜_k = Σ_{j<k}(I − A·DF_eval)^j A:
  I − 𝒜_k·DF = (I − A·DF_eval)^k + 𝒜_k·(DF_eval − DF).
The first term is (−Aδ)^k, which is tiny: ρ = 0.054, and 828 shows Aδ is damped to 2–3 % on A's outputs.

The second term is the new requirement. DF_eval is whatever code applies the "true" derivative, and the term is bounded by ‖𝒜_k ε‖ with ε = DF_eval − DF. With ‖𝒜_k‖ ≈ σ₁ = 666, Z₁ ≤ 0.1 needs the evaluator's error, *weighted along A's input directions*, at the level
  (Σ σ_i² ⟨v_i, ε h⟩²)^{1/2} ≲ 0.1 per unit h,
which is about 1.5e-4 relative along v₁ and looser down the singular tail. This is the 807 wall (3e-4 relative along amplified directions), moved from the model onto the evaluator.

The difference is that the evaluator only has to be *applied*, never inverted. So it can be a slow, high-accuracy, single-domain linearised period integrator:
- No disc/strip split, so no Kelvin edge datum and no overlap closure. The 2 % defect came from exactly that split (812–814).
- Its error is truncation-class, and the existing stage-1–3 integrator error machinery (488–491: Lobatto trajectory defect, tail coupling at second order, aliasing as operator error) is built for exactly this kind of a-posteriori bound.

What exists: certified-integrator infrastructure for the near (disc) problem. Y₀ is a space-time residual of the orbit (resw.py).
What does not exist: a linearised one-period integrator on the *full* domain, r ≤ 48 with the DtN exterior boundary condition G48, that bypasses the Kelvin strip. That is the build item. Its cost is one forward linearised period per application, and Z₁ needs about 9 applications (v1–v9 directions plus the tail bound via the 827 certificate).

Status of the budget with this audit:
- Y ≈ 6.4e-5 (Y factor 1.0006).
- Z₂_A·factor ≈ 1.03 × 1576 (tail probabilistically certified).
- 2·Y·Z₂ ≈ 0.195.
- This needs (1 − Z₁)² > 0.195, i.e. **Z₁ < 0.56**, which is looser than the 0.1 above. So the evaluator needs A-weighted accuracy of about 0.5 per unit input, i.e. roughly **8e-4 relative along v₁**. That is 25× tighter than the 2 % Kelvin closure, and is the target for the full-domain evaluator.
