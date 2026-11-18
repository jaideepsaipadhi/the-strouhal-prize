# Referee report on 387 (Lemma T′) and 388 (buffer Schur), 2026-11-18

## 387 — verdict: lemma ACCEPT; numbers AMEND (sensitive to the separated shear layer)

Checked line by line:
- Step 1 (energy): ⟨U·∇u, u⟩ = 0 (div U = 0, u|∂B = 0, u ∈ H¹) ✓; u·(∇U)u = u·(sym∇U)u ≥ −σ|u|² pointwise, with σ taken as a time-sup ✓.
- Step 2 (Hilbert): on range Q there is no k = 0 component, so H is unitary on L²(𝕋) at each fixed x ✓. Cauchy–Schwarz in t, then in x,
  with Ū = sup_t|U|, is valid for time-dependent U ✓. The ∂_t, νΔ and Leray terms are as in 04 ✓.
- Step 3: the quadratic in √x is re-derived and gives the stated bound exactly ✓. The moment vector of a probability measure lies in the closed convex hull of
  the range ✓ (closure is needed: 𝒟 is unbounded).
- Note: 04/T′ give an a priori bound only. **Surjectivity** of QLQ comes from 09 (Lemma S2, continuation); this must be cited when T′ is used as
  an inverse (388 does so).

**Finding R387-1 (significant, numbers).** 387's model contains only the attached boundary layer and the free stream. A
**separated shear layer** puts high strain at non-zero speed (Ū ≈ ΔU/2), which is exactly the combination T′ is sensitive to. Adding a tanh
mixing layer (ΔU = 1.5, thickness δ_s) to the model:

| δ_s | 0.06 | 0.08 | 0.10 | ≥ 0.12 |
|---|---|---|---|---|
| T*, k₀ (Re 50) | 23.1, 60 | 18.6, 49 | 15.8, 41 | 15.4, 40 |

So **387's k₀ ≈ 40 holds only if the near-wake shear layers have σ_max ≲ ΔU/(4·0.1) ≈ 3.75**. Physically the layer leaves the
cylinder with roughly the thickened boundary layer at separation (≳ δ = 0.156), so the gain is plausible, but this is not shown. The orbit's cell enclosures
of (Ū, σ, g) decide it. The 387 headline must read **k₀ ≈ 40–60 (IND)**.

## 388 — verdict: lemma ACCEPT; band-reduction claim REJECTED as stated (conditional on ε_E)

Checked:
- S − S_B = −PLQ·T·E·QLP from QLQ·T = I_Q ✓. Neumann series and the block inverse ✓. Norm pairing is consistent if ε_E is measured in L²-data, ℓ in
  H¹(tail) → core-data, and τ in L² → H¹ ✓.
- T must be an inverse, not just a bound: cite 09 Lemma S2 (surjectivity), applied with k₀ := k_c ✓ (the τ table already uses β(k_c)).

**R388-1 (serious).** The smallness ε_E ≈ ‖QLP‖·q^w assumes that the tail response decays in k from the cut at the **solution's**
harmonic ratio q. That is unproved and likely false as a mechanism. The decay of the inverse off the diagonal in k is a Combes–Thomas question: with
τ·ℓ ≈ 21, conjugating by e^{αk} only gives α ~ 1/(τℓ) ≈ 0.05, i.e. ≈ 0.95 per harmonic. The ledger had already measured this
(B_REDUCTION B1: "Combes–Thomas decay too weak (~0.008/harmonic)"). 383 §3 also showed that the per-harmonic H¹ coupling
‖∇(ikΩ − νΔ)⁻¹‖·|u₁| exceeds 1 up to k ~ 120. If the decay is that slow, the buffer needs w ~ 10²: still float only, but a coupled float solve
over ~100 harmonics. That is the cost 382 was trying to avoid, and **the claimed 120 → 60 / 66 → 55 does not follow.**

**R388-2.** ε_E is finite and computable (388 §1 is right about that). The claim should be **conditional**: "the band end is k_c, where w is set by
the measured ε_E(w)". One float run measuring ‖E·QLP‖ against w decides it.

**R388-3.** Using the lemma in NK means taking A = L⁻¹ (exact) and bounding ‖L⁻¹‖ through the block formula. Its entries τ²ℓ‖QLP‖s can be large.
364's NK budget (b = 294) must be re-derived with this ‖A‖. Not addressed in 388.

**R388-4.** The interface (L²-data into the core, k = 0 rows) is OPEN, as 388 itself states.

**R388-5 (minor).** The prior art should be noted: B_REDUCTION B1 already observed that the Schur closure needs "the band block of the core inverse
at the cut". 388 makes it explicit with a float buffer, which is new in form but not in idea.

## Net
- 387: **a PROVED improvement of Lemma T**; the gain is real if the shear layers aren't too thin (k₀ 68 → 40–60).
- 388: **a PROVED identity**; whether it reduces the certified band rests entirely on ε_E(w), which is unproved and possibly slow (Combes–Thomas
  0.95/harmonic). Status: reduction CONDITIONAL; decisive datum = measured ε_E(w).
- 386's Re = 50 recommendation is unaffected.
